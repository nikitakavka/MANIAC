# Surface Generation Protocol

This is the generic surface-generation protocol for ASDKit. It is material-agnostic, but every material pair needs explicit composition, density, passivation, and validation choices.

## Inputs

- material label and role: growth surface (GS) or non-growth surface (NGS);
- seed source: CIF, COD ID, or existing structure;
- composition and density target;
- MD/backend card: calculator, timestep, thermostat, temperatures, phase lengths, trajectory count;
- passivation table for cleavage-created dangling bonds;
- site-class definitions and validation anchors.

## Stages

1. **Seed build/validation**
   - Build or load a crystal/proxy seed.
   - Check formula, density, cell, close contacts, and provenance.
   - Render a preview when useful.

2. **Bulk generation**
   - Run the approved pre-melt/melt/quench card through the chosen final bulk frame.
   - Do not use zero-step defaults for generation.
   - Record all deviations from the intended run card.

3. **Topology and geometry validation**
   - Check hard close contacts.
   - Check coordination proxies.
   - Compare initial and final networks for retained seed-bond fraction and new-bond fraction.
   - Do not promote thermally distorted structures that retain the starting bond graph.

4. **Cleavage and passivation**
   - Cleave accepted bulk structures into slabs.
   - Passivate cleavage-created dangling bonds according to the material-specific table.
   - Prefer cut-bond-tracked passivation over global capping unless explicitly justified.
   - Check H valence and nonbonded contacts.

5. **Post-cleavage conditioning**
   - Relax passivation-placement artifacts before finite-temperature sampling.
   - Run approved anneal/quench/relax or stability protocol.
   - If sanity fails, mark the annealed branch suspect and fall back to the last valid structure.

6. **Site classification and clusters**
   - Classify exposed O/N/Si/H motifs using the material-specific site classifier.
   - Keep total density, accessible density, and persistence separate.
   - Export representative clusters for screening.

## Outputs

- surface report/record with status;
- structure path and hashes;
- site counts and densities;
- representative clusters;
- caveats and failed checks.

## Guardrails

- Surface models are uncertainty objects.
- Never hide failed anneals or passivation sanity failures.
- Do not claim final selectivity from a surface checkpoint alone.
- Long GPU/UMA jobs must follow `docs/md_batch_workflow.md`.
