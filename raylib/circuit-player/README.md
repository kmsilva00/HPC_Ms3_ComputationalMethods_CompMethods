# Circuit Player (C++17 + raylib)

A small viewer for precomputed circuit measurements. It does **not** simulate electrical behavior; it plays back measurements already stored in CSV files.

## Requirements

- C++17 compiler
- CMake 3.16+
- raylib 4.x or newer, installed and discoverable by CMake

## Build

```sh
cmake -S . -B build
cmake --build build
./build/circuit-player
```

Run from the project root so the relative `data/` and `assets/` paths resolve. On Windows, run `build/Debug/circuit-player.exe` or `build/Release/circuit-player.exe`, depending on your generator.

## CSV formats

The example files in `data/` are runnable sample input.

`components.csv`
```csv
id,type,x,y
P1,power_in,80,180
R1,resistor,260,180
D1,diode,430,180
G1,gate,260,350
LC1,load_cell,430,350
```

`connections.csv`
```csv
from,to
P1,R1
R1,D1
G1,LC1
```

`measurements.csv`
```csv
component_id,timestamp,value
P1,0.0,5.0
R1,0.0,100.0
...
```

- Timestamps are simulation seconds and may be different for each component.
- Measurements are sorted on load; duplicate timestamps are allowed, and the last row at a duplicate timestamp wins after stable sorting.
- Before a component's first sample, the displayed value is `—`.
- The sample-and-hold lookup displays the most recent sample at or before the current simulation time.
- The CSV reader supports quoted fields and commas inside quoted fields, but not multiline quoted fields.
- Component IDs and type names are case-sensitive. Supported types: `diode`, `resistor`, `power_in`, `gate`, `load_cell`.
- The example units are defaults only. Change them in `src/Circuit.h` to match the meaning of your data.

## Controls

- Space: play/pause
- Home: restart and pause
- Left / Right: seek backward / forward by 1 second
- Up / Down: increase / decrease playback speed
- Click timeline: seek
- Click `Play` / `Pause`: toggle playback
- Click `Reset`: restart
- Click speed label: cycle through 0.25x, 0.5x, 1x, 2x, 4x

## Design notes

- `CircuitModel` owns components, connections and measurements.
- `CsvLoader` loads and validates input.
- `PlaybackController` owns the simulation clock and sample-and-hold lookup.
- `Renderer` owns raylib textures and drawing.
- Textures are cached by component type and unloaded on shutdown.
- Connections are drawn between approximate component centers. For actual circuit diagrams, extend `Connection` with source/target pin names or pin coordinates.
