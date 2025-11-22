void setLED(int LED, int sts)
{
  if (sts>0){
    digitalWrite(LED, HIGH);
  }
  else {
    digitalWrite(LED, LOW);
  }
}