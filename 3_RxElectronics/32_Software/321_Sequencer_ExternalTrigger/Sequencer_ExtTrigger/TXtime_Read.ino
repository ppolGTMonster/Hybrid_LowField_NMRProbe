void TXtime_Read() {

  Analog_Buffer=0;
  for(int i=0;i<FILTER_LEN;i++){
    Analog_Buffer = Analog_Buffer + analogRead(In_Poti);
  }

  Analog_Buffer = Analog_Buffer/FILTER_LEN;
  seq_TxTime_temp = (sens_TxTime * Analog_Buffer) + seq_TxTime_min; 

  //Round to 50µs steps
  seq_TxTime_temp = seq_TxTime_temp-(seq_TxTime_temp%50);

  if (seq_TxTime_temp != seq_TxTime_us){
    seq_TxTime_us = seq_TxTime_temp;
    Serial.println("   --  TxTime Set:" + String(seq_TxTime_us)+"us");

    calculateSequenceTimes();
  } 
}
