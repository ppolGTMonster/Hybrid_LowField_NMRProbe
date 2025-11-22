void IRAM_ATTR ISR_Hall() {

  if(enableHWinterrupt==1){
    Trig_Hall_active = 1;
  }
}