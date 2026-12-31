<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="logo/HELIOS_logo-on-dark.svg">
    <img src="logo/HELIOS_logo.svg" alt="HELIOS" width="520">
  </picture>
</p>

Standalone fast simulation package that runs in the ROOT framework (version 6, tested with 6.32.04).
Designed to aid systematic studies of measurements of photons and lepton pairs in high energy
p+p, p+A and A+A collisions, in particular with PHENIX.

All necessary files of the package are in [HELIOSLibrary](HELIOSLibrary), example code is in the top
directory. After updating the download locations in `HELIOSLibrary/HELIOSLibrary.h` and
`HELIOSLibrary/GPRfiles/GPRFileNames.h`, the example code can be executed at the ROOT prompt, e.g.

```
root [0] .x TestDecay.C                      simulation, writes output/TestDecay.root
root [1] .x plotting/Plot_TestDecay.C        reads and plots the histograms
```

The plotting macros need the [MyPlot](https://github.com/axeldrees/MyPlot) repository next to HELIOS.

**Full documentation: [Readme.txt](Readme.txt)**
