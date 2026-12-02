# Replay an EDF over Lab Streaming Layer

> **Status: hidden.** This experimental code is kept in the repository but is
> not currently compiled or linked: `main.cpp` and the Makefile do not reference
> `online/`, and the `LSL=` build option has been removed. The instructions
> below describe how it was wired in and need that wiring restored to apply.

## Find and read LSL streams

Build Luna with an installed liblsl SDK as described below. Scan for visible
outlets with `./luna --scan-inlets timeout=2`. Add `name=`, `source-id=`, or
`type=` to limit the scan.

Read one selected stream and print a trailing running mean for each channel:

```sh
./luna --read-inlet source-id=luna-replay method=mean window=10
```

The reader waits for the matching stream, then prints one tab-separated row
per channel sample with its timestamp, raw value, and running mean.
`--read-inlet` reads until interrupted. `window` is measured in samples.
`timeout` controls how long stream discovery waits, in seconds.

Set `LSL` to the absolute path of a prebuilt liblsl SDK with headers in
`include/` and the library in `lib/`. On macOS, it can also point directly to
`lsl.framework` from the upstream installer. Use Luna's usual build options
alongside `LSL`.

```sh
make ARCH=MAC FFTW=/opt/homebrew LSL=/Library/Frameworks/lsl.framework luna
./luna --senddata recording.edf sig=C3,C4
```

Luna publishes the selected channels in one outlet named `LunaReplay` (source
ID `luna-replay`, type `EEG`). The channels must share a recorded sampling rate.
The outlet carries each channel's label and physical units. Replay runs once
at the original pace and preserves EDF+D gaps.

Open an LSL inlet for `luna-replay` on the same machine or lab network. Luna
waits indefinitely for an inlet before replay. Set `wait=60` for a 60 second
timeout or `wait=0` to start immediately. Set `name=`, `source-id=`, or `type=` to
override the advertised metadata. Use a distinct source ID for each
simultaneous replay. Run `luna --senddata --help` to see the options.
