# eureca
# Research Proposal: The Space-Time Geometry of Carry Waves in Binary Arithmetic

## Abstract

Binary addition is conventionally treated as an instantaneous arithmetic operation. In physical implementations, however, addition proceeds through the propagation of carry information between neighbouring bit positions.

This project proposes a dynamical representation of binary addition in which carries are treated as propagating signals on a one-dimensional lattice. The resulting evolution may be visualised as a space-time diagram analogous to those used in cellular automata and statistical mechanics.

The primary objective is to investigate whether carry propagation exhibits geometric, statistical, or emergent structures that are obscured by conventional arithmetic representations.

The project is exploratory and computational, with an emphasis on visualisation, measurement, and the discovery of novel observables.

## Motivation

Cellular automata demonstrate how complex global behaviour can emerge from simple local interactions.

Binary arithmetic possesses similar locality properties:

- information propagates between neighbouring bits
- carries are generated, transmitted, and extinguished
- computation unfolds over time rather than occurring instantaneously

While carry propagation has been extensively studied in hardware design and probability theory, it is rarely examined as a dynamical system in its own right.

This project explores the hypothesis that arithmetic operations can be represented as space-time processes whose geometry contains useful information.

## Central Question

What structures emerge when binary addition is viewed as a local information propagation process rather than as a static arithmetic transformation?

## Research Questions

### RQ1: Space-Time Structure

What geometric structures arise in carry-wave evolution diagrams?

Examples:

- propagation fronts
- branching events
- annihilation events
- persistent motifs
- self-similar structures

### RQ2: Statistical Properties

What statistical laws govern carry-wave behaviour?

Examples:

- carry lifetime
- carry density
- propagation distance
- event clustering
- avalanche distributions

### RQ3: Dynamical Observables

Can useful observables be defined for carry-wave systems?

Candidate metrics:

- carry-wave entropy
- carry correlation length
- carry persistence
- information propagation velocity
- interaction count
- spatial occupancy

### RQ4: Arithmetic Classes

Do different families of integers generate distinguishable carry-wave geometries?

Candidate classes:

- random integers
- powers of two
- Mersenne numbers
- highly composite numbers

## Representation

Each bit position is treated as a cell in a one-dimensional lattice.

Carry propagation is represented explicitly through time.

For an addition operation:

a + b

the evolution is represented as:

Initial state
↓
Carry generation
↓
Carry propagation
↓
Carry extinction
↓
Stable result

The resulting space-time diagram is analogous to a cellular automaton evolution plot.

## Methodology

### Phase 1: Carry Dynamics Simulator

Implement a binary addition engine that records:

- carry creation events
- carry movement
- carry termination
- spatial position
- time step

Output:

- complete carry traces
- space-time diagrams

### Phase 2: Structured Ensembles

Before examining random additions, begin with carefully chosen ensembles that are likely to generate visually rich and geometrically distinctive space-time diagrams.

Candidate ensembles:

- **n + 1** — pure carry chains whose length reflects bit run-length statistics
- **n + n** — carry at every position where bit k is 1, probing bit-density of the operand
- **n + (n >> 1)** — overlapping structure with a one-bit offset, producing interference-like patterns
- **n + reverse_bits(n)** — palindromic interaction, expected to yield symmetric or anti-symmetric carry geometry

Rationale:

Random pairs serve as a null model but are unlikely to build visual intuition. Structured ensembles are information-rich per diagram and allow the observer to identify motifs, symmetries, and anomalies before scaling to large statistics.

### Phase 3: Visual Exploration

Generate large collections of carry-wave diagrams from both structured and random ensembles.

Investigate:

- repeated motifs
- rare events
- geometric patterns
- possible self-similarity
- ensemble-specific signatures

Primary goal:

develop intuition regarding the geometry of arithmetic processes.

### Phase 4: Observable Definition

Define quantitative measures including:

- maximum wave extent
- wave lifetime
- total occupied space-time volume
- entropy measures
- event density
- correlation functions

Evaluate behaviour across increasing bit widths.

### Phase 5: Large Scale Statistics

Generate large ensembles of additions.

Example scales:

- 10^7 additions
- 10^8 additions
- 10^9 additions

Measure distributions for all observables.

### Phase 6: Arithmetic Family Comparison

Compare carry-wave statistics for:

- random integers
- powers of two
- numbers near powers of two

Determine whether arithmetic structure influences dynamical behaviour.

## Deliverables

### Software

Open-source framework for:

- carry-wave simulation
- space-time visualisation
- statistical analysis

### Visual Catalogue

Collection of representative carry-wave patterns.

### Statistical Report

Characterisation of observed distributions and scaling behaviour.

### Research Note

A short paper describing:

- representation
- observables
- experimental findings
- open questions

## Success Criteria

Minimum Success

- Develop a reproducible space-time representation of carry propagation.
- Produce visualisations and descriptive statistics.

Moderate Success

- Define useful dynamical observables not commonly used in arithmetic analysis.
- Identify non-trivial scaling behaviour.

High Success

- Discover persistent geometric structures or statistical regularities that appear to be absent from the existing carry-propagation literature.
- Publish a short exploratory note on arithmetic viewed as a local dynamical system.

## Long-Term Vision

This project is not intended as an attack on any specific number-theoretic problem.

Instead it explores a broader perspective:

Arithmetic may be viewed not only as a collection of abstract operations but also as a system of local information flows.

By making those flows explicit, it may be possible to identify structures and invariants that are invisible in conventional symbolic representations.