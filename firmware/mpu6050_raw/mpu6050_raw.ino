// Step 1: read an MPU-6050 (accelerometer + gyroscope + temperature) over I2C
// on an ESP32-S3 and print raw values to the Serial Monitor (115200 baud).
//
// Note: the MPU-6050 has NO magnetometer. It gives orientation (tilt), which is
// needed later to turn magnetometer readings into a proper 3-axis field vector.
#include <Wire.h>

const int SDA_PIN = 8;        // change to the pins you wired
const int SCL_PIN = 9;
const uint8_t MPU = 0x68;     // AD0 to GND -> 0x68 (AD0 to 3V3 -> 0x69)

int16_t read16() {
  uint8_t hi = Wire.read();
  uint8_t lo = Wire.read();
  return (int16_t)((hi << 8) | lo);
}

void setup() {
  Serial.begin(115200);
  Wire.begin(SDA_PIN, SCL_PIN);
  Wire.beginTransmission(MPU);
  Wire.write(0x6B);           // PWR_MGMT_1: the chip starts asleep
  Wire.write(0x00);           // 0 = wake up
  Wire.endTransmission(true);
}

void loop() {
  Wire.beginTransmission(MPU);
  Wire.write(0x3B);           // first data register (accel X high byte)
  Wire.endTransmission(false);
  Wire.requestFrom(MPU, (uint8_t)14, (uint8_t)true);

  int16_t ax = read16(), ay = read16(), az = read16();
  int16_t t  = read16();
  int16_t gx = read16(), gy = read16(), gz = read16();

  // Default ranges: +-2 g -> 16384 LSB per g, +-250 deg/s -> 131 LSB per deg/s
  Serial.printf("a[g] %.2f %.2f %.2f | g[deg/s] %.1f %.1f %.1f | T %.1f C\n",
                ax / 16384.0, ay / 16384.0, az / 16384.0,
                gx / 131.0, gy / 131.0, gz / 131.0,
                t / 340.0 + 36.53);
  delay(200);
}
