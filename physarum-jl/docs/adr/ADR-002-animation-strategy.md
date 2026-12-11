# ADR-002: Animation Strategy
**Date:** 2026-05-22
**Status:** Accepted

## Context
The success criteria require demonstrating the "evolution" of the Jones and Tero models forward in time. We need a way to visualize thousands of ticks of simulation cleanly in a Pluto notebook.

## Decision
We will use Makie's `record` functionality to generate an MP4 video (or GIF) of the simulation's evolution, and then embed that video playback directly into the Pluto notebook cell.

## Rationale
- Live re-rendering of complex heatmaps and scatter plots via `PlutoUI.Clock` or live `Observables` for 1000+ frame simulations pushes too much data over the WebSockets connection, often freezing or lagging Pluto notebooks.
- Generating a video file server-side (in the Julia process) and serving the finished MP4/GIF is highly robust and smooth for the end-user.
- It satisfies the "no manual time-scrubbing controls" requirement natively via standard HTML video playback.

## Alternatives Considered
| Option | Rejected Because |
|---|---|
| PlutoUI.Clock with Observables | High likelihood of causing notebook lag and browser memory issues for long simulations. |
| Saving image sequences | Clutters the filesystem and is harder to synchronize for playback in the browser. |

## Consequences
The notebook cell containing the animation will take longer to execute initially (as it must compute all ticks and encode the video), but playback will be perfectly smooth.
