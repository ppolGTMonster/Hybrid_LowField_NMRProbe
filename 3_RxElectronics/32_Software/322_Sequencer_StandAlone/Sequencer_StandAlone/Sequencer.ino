void Sequencer(int stsHall, int stsBp, int stsTx, int stsRx, int stsADC, int stsDeB){

/* 
stsHall: switch on/off Hall sensor
stsBp: switch on/off Bp Generator
stsTx: switch on/off Tx Pulse
stsRx: switch on/off ~Rx Enable
stsADC: switch on/off ADC
stsDeB: switch on/off Debouncing 
*/

  if(stsHall==1){ // Hall Sensor on, extra LED on Board
    digitalWrite(Out_Hall, HIGH);
  }
  else {
    digitalWrite(Out_Hall, LOW);
  }


  if(stsBp==1){ // Bp on, use one LED
    digitalWrite(Out_BPol, HIGH);
    digitalWrite(LED_H1, HIGH);
  }
  else {
    digitalWrite(Out_BPol, LOW);
    digitalWrite(LED_H1, LOW);
  }


  if(stsTx==1){ // Tx on, use one LED
    digitalWrite(Out_NMRTx, HIGH);
    digitalWrite(LED_H2, HIGH);
  }
  else {
    digitalWrite(Out_NMRTx, LOW);
    digitalWrite(LED_H2, LOW);
  }


  if(stsRx==1){ // ~Rx Enbl  on, use one LED
    digitalWrite(Out_RxEnbl, HIGH);
    digitalWrite(LED_H3, HIGH);
  }
  else {
    digitalWrite(Out_RxEnbl, LOW);
    digitalWrite(LED_H3, LOW);
  }


  if(stsADC==1){ // ADC is "on" (no extra pin) -> switch on LED 1&2
    digitalWrite(LED_H1, HIGH);
    digitalWrite(LED_H2, HIGH);
  }
  else {
    digitalWrite(LED_H1, LOW);
    digitalWrite(LED_H2, LOW);
  }


  if(stsDeB==1){ // Debouncing -> Put everything low
    digitalWrite(LED_H1, HIGH);
    digitalWrite(LED_H2, HIGH);
  }
  else {
    digitalWrite(LED_H1, LOW);
    digitalWrite(LED_H2, LOW);
  }
}
