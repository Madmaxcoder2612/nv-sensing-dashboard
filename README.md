# 03 · NV-centre sensing and magnetometer dashboard

![License](https://img.shields.io/badge/license-MIT-green)
![Status](https://img.shields.io/badge/status-early%20stage-orange)

A learning project on quantum magnetic sensing: simulate how a nitrogen-vacancy (NV) centre in diamond senses a 3-axis magnetic field, measure the same field with a real MEMS magnetometer on an ESP32-S3, and compare both in a live dashboard. A later step adds a plausibility check between the sensors, which is the functional safety angle.

> **Disclaimer:** there is no real NV-centre hardware in this project. The NV part will be a simulation and will always be labelled as one. The magnetometer part will use real data once the sensor arrives. Nothing here is a validated measurement.

## Status

| Step | State |
|---|---|
| 1. Read an MPU-6050 (accelerometer + gyro) on the ESP32-S3 | Sketch written, [firmware/mpu6050_raw](firmware/mpu6050_raw/mpu6050_raw.ino); not yet run on the board |
| 2. Project goal written by the author | Pending |
| 3. NV (ODMR) simulation and 3-axis field fit | Not started |
| 4. Real magnetometer, calibration, live dashboard | Waiting on the sensor |
| 5. Cross-check between sensors | Not started |

## Hardware

- ESP32-S3 board, programmed with the Arduino IDE (board package: esp32 by Espressif Systems, board "ESP32S3 Dev Module").
- MPU-6050 breakout. It has **no magnetometer**. It supplies tilt for compensation.
- A 3-axis magnetometer breakout (to be bought).

## Limitations

- Simulation is not hardware. Real NV sensing needs a diamond sample, a laser, a microwave source and a photodetector.
- Early stage: no tests or CI yet. They will be added together with the Python simulation.

## License

MIT, see [LICENSE](LICENSE).
