void Func_TimeDelay(uint32_t deltime_us){

uint32_t time_ms = deltime_us-(deltime_us%1000);
uint32_t time_us = deltime_us - time_ms;

  if (time_ms>0){
    delay(time_ms/1000);
  }
  if (time_us >0){
    delayMicroseconds(time_us);
  }
}