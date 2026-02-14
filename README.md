# Airy Functions Root Finding

This program implements numerical methods for finding roots of Airy functions Ai(x) and Bi(x) on the negative interval [-16, -5]. Airy functions are special functions that solve the differential equation y'' = x·y.

## Mathematical Background

Airy functions Ai(x) and Bi(x) are linearly independent solutions to the Airy equation:
y'' = x·y
On the negative real axis, these functions exhibit oscillatory behavior with an infinite number of roots. This program finds these roots using two different numerical methods:
- **Simple iteration method** (fixed-point iteration)
- **Secant method** (chord method)