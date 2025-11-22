/**********************************************************************/
//    Software for Sequencer with external Triggers (like e.g. with an NI Labview Code) 
//    Functionality: 
//          * Hall Sensor Readout
//          * Conventional NMR RF Excitation (after initial Trigger)
//
//    Copyright (c) 2025 Pavel Povolni, Tuebingen, Germany
//    MIT LICENSED
//    Have fun guys!
/**********************************************************************/

// Define I2C Protocol
#include <Wire.h>
//#include <esp_timer.h>
// #define SDA 4
// #define SCL 5

// Variables used I2C Transmit for Hall Sensor
#define kNOERROR 0
#define kDATATOOLONGERROR 1
#define kRECEIVEDNACKONADDRESSERROR 2
#define kRECEIVEDNACKONDATAERROR 3
#define kOTHERERROR 4

// LED Pins
#define LED_H1 D8
#define LED_H2 D9
#define LED_H3 D10

// Input TTL Signals
#define Trig_HallSens D7  // Input Hallsensor Trigger
#define Trig_PolPuls D6   // Input PolPuls Trigger
#define Trig_Button D3    // Input Button Trigger

// Input Analog Signals
#define In_Poti A0  // Input TimeSet
#define FILTER_LEN  5 // Amount of averaged readouts

// Output TTL Signals
#define Out_BPol D1   // Output BP Puls Trigger
#define Out_NMRTx D2  // Output Gating für NMR AWG

// Hall Sensors
#define Hall_Sensitivity_1000 2.0  // 1000 Gauss Type
#define Hall_Sensitivity_500 4.0   // 500  Gauss Type

// Sequence
#define SeqINTR_us 25 //µs, Sequence-Timer Interrupt (every tigger time)  


// Setup Hall Sensor
const long i2cclock = 100000;  // Baud/Hz, I2C Rate
const float Hall_Sensitivity = Hall_Sensitivity_500;  // Here: 50mT Type used
const int Address_H1 = 96;  // I2C Address
const int Repeat_Steps = 1000;  //Number of averaged values, these values are averaged arithmetically.
const int hall_mode = 0; // Hall Mode: Single-Ended Operation, reports mag data from X/Y/Z
int64_t xd = 0; // Measure Data - Return Value
int64_t yd = 0;
int64_t zd = 0;
int64_t td = 0;

// Serial Connection to Computer (USB)
const long baud_rate = 115200;
const int num_decimal = 6;  //  Number of decimal places in the serial output

// Interrupt Variables
int Trig_Hall_active = 0;
int Trig_BP_active = 0;
int Trig_Button_active = 0;
int enableHWinterrupt = 1;

// Timings Sequence in µs
const uint32_t seq_BpTime_us = 5984000; //µs, Pre-Poalrization Time = 5.984 Sec
const uint32_t seq_PolTimeSum_us = 6000000; //µs, Time of whole Excitation Time (Tx Pulse + PrePol) = 6 sec
const uint32_t seq_delay_end = 1000; //µs, Time between End of Tx Pulse and End of overal Excitation Time (ADC start) = 1 ms
const uint32_t seq_Entprell_Trig_us = 1000000; //µs, Time to Debounce Trigger (avoid multiple exciation because of Ringing or EMC)  = 1 sec

uint32_t seq_TxTime_us = 500; //µs, On-Time Tx Pulse (can be changed manually on PCB)
uint32_t seq_TxTime_temp = 0;

// Tx Time Setting
uint32_t Analog_Buffer=0;
const uint32_t seq_TxTime_min = 100;  //µs, Minimum Duration Tx Pulse
const uint32_t seq_TxTime_max = 10100;  //µs, Maximum Duration Tx Pulse
const double sens_TxTime = 2; 

unsigned long previousMillis = 0;  // last time manual setting was updated
const long interval = 500;  //ms, interval at which manual setting is read out (during idle) 


// Help Variables
uint32_t seq_time = 0;
uint32_t seq_timepoints[] = {0,0,0,0,0};
int seq_running = 1;
bool Hall_Seq_triggered = false;

// ESP32 Timer
hw_timer_t * SeqTimer = NULL;
portMUX_TYPE SeqTimer_MUX = portMUX_INITIALIZER_UNLOCKED;

// Prototype Functions
String Hall_Read_Full_Loop(int, String);
uint16_t Hall_Read(int, uint8_t, uint32_t&);
uint16_t Hall_Write(int, uint8_t, uint32_t);
long SignExtendBitfield(uint32_t, int);
void setLED(int);
void Hall_Read_Single(int);
void Hall_SetCustomer_Access(int, String);
void TXtime_Read();
void calculateSequenceTimes();
void IRAM_ATTR ISR_Hall();
void IRAM_ATTR ISR_BP();
void IRAM_ATTR ISR_Button();
void IRAM_ATTR SequenceITR();
void Func_TimeDelay(uint32_t);

// Structure 1 Serialline
String Text_H1 = "";
String Text_Total = "";



void setup() {

  // Start I2C  
  Wire.begin(SDA, SCL);
  Wire.setClock(i2cclock);
  
  // Set LED Outputs
  pinMode(LED_H1, OUTPUT);
  pinMode(LED_H2, OUTPUT);
  pinMode(LED_H3, OUTPUT);

  // Set TTL Outputs
  pinMode(Out_BPol, OUTPUT);
  pinMode(Out_NMRTx, OUTPUT);

  // Set TTL Inputs
  pinMode(Trig_HallSens, INPUT);
  pinMode(Trig_PolPuls, INPUT);
  pinMode(Trig_Button, INPUT);

  // Set ADC
  analogContinuousSetWidth(12);
  analogContinuousSetAtten(ADC_11db);

  // Serial Communication with PC
  Serial.begin(baud_rate);
  
  
  while (!Serial) {}
  delay(10);  //  Wait 10ms to be on the safe side

    
  //SeqTimer = timerBegin(1000000);   //Frequenz 1MHz -> 1µs ClockTime, counting up (true)
  SeqTimer = timerBegin(40000);   //Frequenz 40khz -> 25µs ClockTime, counting up (true)
  timerAttachInterrupt(SeqTimer, &SequenceITR); // Edge Triggered (true);
  //timerAlarm(SeqTimer, SeqINTR_us,true,0);  // Trigger every 5µs
  timerAlarm(SeqTimer, 1,true,0);  // Trigger every 5µs

  // Attach Interrupt
  attachInterrupt(Trig_HallSens, ISR_Hall, RISING);
  attachInterrupt(Trig_PolPuls, ISR_BP, RISING);
  attachInterrupt(Trig_Button, ISR_Button, RISING);
  

  // Initial Run
  calculateSequenceTimes();  

  setLED(LED_H1);
  setLED(LED_H2);
  setLED(LED_H3);
  delay(100);
  setLED(LED_H1);
  setLED(LED_H2);
  setLED(LED_H3);
}

void loop() {

  unsigned long currentMillis = millis();

  if (millis() - previousMillis >= interval) {
    previousMillis = millis();
    TXtime_Read();
  }

  bool succ = false;

// Polarisation Triggered
if (Trig_BP_active>0){
  Serial.println("NMR Seq: START ");

  Trig_BP_active=0;
  enableHWinterrupt = 0;
  seq_running = 1;
  Hall_Seq_triggered = false;

  seq_time = 0;
  timerWrite(SeqTimer, 0);

  setLED(LED_H1);

  while(seq_running<=5){
    if (seq_running==1 && seq_time>seq_timepoints[0] && seq_time<=seq_timepoints[1]){
      // BP Step
      digitalWrite(Out_BPol,HIGH);
      digitalWrite(Out_NMRTx,LOW);

      seq_running = 2; //seq_running+1;
      Serial.println(".. 1-BP");
    }
    if (seq_running==2 && seq_time>seq_timepoints[1] && seq_time<=seq_timepoints[2]){
      // Delay Step
      digitalWrite(Out_BPol,LOW);
      digitalWrite(Out_NMRTx,LOW);

      seq_running = 3; //seq_running+1;
      Serial.println(".. 2-Delay");
    }
    if (seq_running==3 && seq_time>seq_timepoints[2] && seq_time<=seq_timepoints[3]){
      // NMR Tx Step
      digitalWrite(Out_BPol,LOW);
      digitalWrite(Out_NMRTx,HIGH);

      seq_running = 4; //seq_running+1;
      Serial.println(".. 3-Tx");
    }
    if (seq_running==4 && seq_time>seq_timepoints[3] && seq_time<=seq_timepoints[4]){
      // Sequence finished
      digitalWrite(Out_BPol,LOW);
      digitalWrite(Out_NMRTx,LOW);

      seq_running = 5;
      Serial.println(".. 4-finish");
    }
    if (seq_running==5 && seq_time>seq_timepoints[4]){
      // Debounce 
      digitalWrite(Out_BPol,LOW);
      digitalWrite(Out_NMRTx,LOW);

      seq_running = 6;
      Serial.println(".. 5-Debounce Trigger finish");
    }

  }

  digitalWrite(Out_BPol,LOW);
  digitalWrite(Out_NMRTx,LOW);

  //timerStop(SeqTimer);
  seq_time = 0;
 
  Serial.println("NMR Seq: END ");
  enableHWinterrupt = 1;
  setLED(LED_H1);
}

// Hallsensor Readout
  if (Trig_Hall_active > 0) {
    Trig_Hall_active = 0;

    if (Hall_Seq_triggered == false){
      Hall_Seq_triggered = true;

      setLED(LED_H1);
      delay(500);
      Hall_SetCustomer_Access(Address_H1, "Hall 1");  // Set Customer Write Access on ALS31300 (p20 Datasheet)
      delay(250);
      setLED(LED_H1);

      setLED(LED_H2);
      Text_H1 = Hall_Read_Full_Loop(Address_H1, "H1");  // Data is stored in xd,yd,zd,td
      setLED(LED_H2);

      setLED(LED_H3);
      Text_Total = Text_H1 + "|";
      Serial.println(Text_Total);
      setLED(LED_H3);
    }
  }

// Button Triggered
if (Trig_Button_active>0) {
  Trig_Button_active=0;

  // -> Manual Tx 
  Trig_BP_active = 1;
}


}
