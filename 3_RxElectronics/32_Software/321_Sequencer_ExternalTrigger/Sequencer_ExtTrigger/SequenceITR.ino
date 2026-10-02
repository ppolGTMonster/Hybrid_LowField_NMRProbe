void IRAM_ATTR SequenceITR(){
  portENTER_CRITICAL_ISR(&SeqTimer_MUX);

  seq_time = seq_time + SeqINTR_us;

  portEXIT_CRITICAL_ISR(&SeqTimer_MUX);
}