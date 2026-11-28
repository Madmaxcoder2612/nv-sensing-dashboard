// Step 1: read an MPU-6050 (accelerometer + gyroscope + temperature) over I2C
// on an ESP32-S3 and print raw values to the Serial Monitor (115200 baud).
//
// At start-up it also scans the I2C bus and reads the chip's WHO_AM_I register, so you can
// see whether the board is wired correctly and which chip it really carries.
//
// Note: the MPU-6050 has NO magnetometer. It gives orientation (tilt), which is
// needed later to turn magnetometer readings into a proper 3-axis field vector.
#include <Wire.h>

const int SDA_PIN = 8;        // change to the pins you wired
const int SCL_PIN = 9;
const uint8_t REG_WHO_AM_I = 0x75;
const uint8_t REG_PWR_MGMT_1 = 0x6B;
const uint8_t REG_ACCEL_XOUT_H = 0x3B;

uint8_t mpuAddr = 0;          // found at start-up: 0x68 (AD0 to GND) or 0x69 (AD0 to 3V3)

int16_t read16() {
  uint8_t hi = Wire.read();
  uint8_t lo = Wire.read();
  return (int16_t)((hi << 8) | lo);
}

bool readRegister(uint8_t addr, uint8_t reg, uint8_t &value) {
  Wire.beginTransmission(addr);
  Wire.write(reg);
  if (Wire.endTransmission(false) != 0) return false;
  if (Wire.requestFrom(addr, (uint8_t)1, (uint8_t)true) != 1) return false;
  value = Wire.read();
  return true;
}

void scanBus() {
  Serial.println("I2C scan:");
  int found = 0;
  for (uint8_t a = 1; a < 127; a++) {
    Wire.beginTransmission(a);
    if (Wire.endTransmission() == 0) {
      Serial.printf("  device at 0x%02X\n", a);
      found++;
    }
  }
  if (found == 0) Serial.println("  nothing found: check SDA/SCL pins, 3V3 and GND wiring");
}

const char *chipName(uint8_t id) {
  // Commonly documented WHO_AM_I values; confirm in the datasheet if it matters.
  switch (id) {
    case 0x68: return "MPU-6050 (no magnetometer)";
    case 0x70: return "MPU-6500 or a clone (no magnetometer)";
    case 0x71: return "MPU-9250 (has a magnetometer)";
    case 0x73: return "MPU-9255 (has a magnetometer)";
    default:   return "unknown chip";
  }
}

void setup() {
  Serial.begin(115200);
  delay(1500);                // give the USB serial monitor time to connect
  Wire.begin(SDA_PIN, SCL_PIN);
  scanBus();

  uint8_t id = 0;
  if (readRegister(0x68, REG_WHO_AM_I, id)) mpuAddr = 0x68;
  else if (readRegister(0x69, REG_WHO_AM_I, id)) mpuAddr = 0x69;
  if (mpuAddr == 0) {
    Serial.println("No MPU found at 0x68 or 0x69. Fix the wiring and press reset.");
    while (true) delay(1000);
  }
  Serial.printf("MPU at 0x%02X, WHO_AM_I = 0x%02X -> %s\n", mpuAddr, id, chipName(id));

  Wire.beginTransmission(mpuAddr);
  Wire.write(REG_PWR_MGMT_1); // the chip starts asleep
  Wire.write(0x00);           // 0 = wake up
  Wire.endTransmission(true);
  delay(100);
}

void loop() {
  Wire.beginTransmission(mpuAddr);
  Wire.write(REG_ACCEL_XOUT_H);   // first data register (accel X high byte)
  bool ok = (Wire.endTransmission(false) == 0);
  ok = ok && (Wire.requestFrom(mpuAddr, (uint8_t)14, (uint8_t)true) == 14);
  if (!ok) {
    Serial.println("read failed: check wiring");
    delay(500);
    return;
  }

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
