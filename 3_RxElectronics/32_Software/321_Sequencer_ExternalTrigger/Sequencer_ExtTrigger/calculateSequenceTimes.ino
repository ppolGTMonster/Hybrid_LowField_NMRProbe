void calculateSequenceTimes(){
  seq_timepoints[0] = 0;
  seq_timepoints[1] = seq_timepoints[0] + seq_BpTime_us;
  seq_timepoints[2] = seq_timepoints[1] + (seq_PolTimeSum_us - seq_BpTime_us - seq_TxTime_us - seq_delay_end);
  seq_timepoints[3] = seq_timepoints[2] + seq_TxTime_us;
  seq_timepoints[4] = seq_timepoints[3] + seq_Entprell_Trig_us;
}