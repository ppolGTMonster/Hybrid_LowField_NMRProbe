void calculateSequenceTimes(){
  seq_timepoints[0] = 0;
  seq_timepoints[1] = seq_timepoints[0] + t1_us;
  seq_timepoints[2] = seq_timepoints[1] + t2_us;
  seq_timepoints[3] = seq_timepoints[2] + t3_us;
  seq_timepoints[4] = seq_timepoints[3] + t4_us;
  seq_timepoints[5] = seq_timepoints[4] + t5_us;
  seq_timepoints[6] = seq_timepoints[5] + t6_us;
  seq_timepoints[7] = seq_timepoints[6] + t7_us;
  seq_timepoints[8] = seq_timepoints[7] + t8_us;
}