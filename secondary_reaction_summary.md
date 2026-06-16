# Secondary Reaction Network — Summary

*Reactions among product compounds (C–C scission + saturation). Bio-crude is not involved — see `reaction_feasibility.py` for that.*

## Overview

| Metric | Value |
|--------|-------|
| Total reactions enumerated | 1,449 |
| Confirmed (all products observed) | 386 |
| — scission | 306 |
| — saturation | 80 |
| Conditions with confirmed reactions | 12 |

## Confirmed reactions by condition

| Condition | Scission | Saturation |
|-----------|---------:|-----------:|
| A1 | 28 | 10 |
| A2 | 39 | 10 |
| A3 | 40 | 9 |
| A4 | 16 | 5 |
| A5 | 21 | 1 |
| B1 | 28 | 4 |
| B2 | 24 | 3 |
| B3 | 30 | 5 |
| B4 | 35 | 13 |
| Bench-scale | 9 | 3 |
| C1 | 12 | 5 |
| C2 | 24 | 12 |

## Confirmed reactions (top 60 by parent C, then confidence)

| Condition | Parent | Mode | Products | h2 |
|-----------|--------|------|----------|---:|
| A1 | Heptadecane | scission | Octane + Nonane | 1 |
| A1 | Heptadecane | scission | Heptane + 2-Methylnonane | 1 |
| A1 | Hexadecane | scission | Heptane + Nonane | 1 |
| A1 | Hexadecane | scission | Octane + Octane | 1 |
| A1 | Hexadecane | scission | Hexane + 2-Methylnonane | 1 |
| A1 | Pentadecane | scission | Hexane + Nonane | 1 |
| A1 | Pentadecane | scission | Heptane + Octane | 1 |
| A1 | Pentadecane | scission | Pentane + 2-Methylnonane | 1 |
| A1 | Tetradecane | scission | Pentane + Nonane | 1 |
| A1 | Tetradecane | scission | Hexane + Octane | 1 |
| A1 | Tetradecane | scission | Heptane + Heptane | 1 |
| A1 | 1-Cyclohexylheptene | saturation | Heptylcyclohexane | 1 |
| A1 | Heptylcyclohexane | scission | Pentane + Ethylcyclohexane | 1 |
| A1 | Heptylcyclohexane | scission | Hexane + Methylcyclohexane | 1 |
| A1 | Heptylcyclohexane | scission | Heptane + Cyclohexane | 1 |
| A1 | Tridecane | scission | Pentane + Octane | 1 |
| A1 | Tridecane | scission | Hexane + Heptane | 1 |
| A1 | 1-Cyclohexylheptene | scission | Methylcyclohexane + Cyclohexane | 1 |
| A1 | 4-Methyl-1,1'-biphenyl | saturation | 1-Cyclohexylheptene | 6 |
| A1 | (3-Methylpentyl)cyclohexane | scission | 2-Methylbutane + Methylcyclohexane | 1 |
| A1 | (3-Methylpentyl)cyclohexane | scission | 3-Methylpentane + Cyclohexane | 1 |
| A1 | (4-Methylpentyl)cyclohexane | scission | 2-Methylbutane + Methylcyclohexane | 1 |
| A1 | (4-Methylpentyl)cyclohexane | scission | 2-Methylpentane + Cyclohexane | 1 |
| A1 | 1,1'-Bicyclohexyl | scission | Cyclohexane + Cyclohexane | 1 |
| A1 | 1-Methyl-2-pentylcyclohexane | scission | Pentane + Methylcyclohexane | 1 |
| A1 | Cyclohexylbenzene | saturation | 1,1'-Bicyclohexyl | 3 |
| A1 | Hexylcyclohexane | scission | Pentane + Methylcyclohexane | 1 |
| A1 | Hexylcyclohexane | scission | Hexane + Cyclohexane | 1 |
| A1 | 1,2,3,4-Tetrahydro-1,8-dimethylnaphthalene | saturation | 1,1'-Bicyclohexyl | 3 |
| A1 | 1,2,3,4-Tetrahydro-5,7-dimethylnaphthalene | saturation | 1,1'-Bicyclohexyl | 3 |
| A1 | 1-Methylcycloundecene | saturation | 1-Methyl-2-pentylcyclohexane | 1 |
| A1 | 2,3-Dihydro-1,4,7-trimethyl-1H-indene | saturation | 1,1'-Bicyclohexyl | 3 |
| A1 | (1-Methylbutyl)cyclohexane | scission | Pentane + Cyclohexane | 1 |
| A1 | (2-Methylbutyl)cyclohexane | scission | 2-Methylbutane + Cyclohexane | 1 |
| A1 | 1,2,3,4-Tetrahydro-1-methylnaphthalene | saturation | Trans-2-Methyldecalin | 3 |
| A1 | 1,2,3,4-Tetrahydro-5-methylnaphthalene | saturation | Trans-2-Methyldecalin | 3 |
| A1 | 1-Pentylcyclohexene | saturation | Pentylcyclohexane | 1 |
| A1 | Pentylcyclohexane | scission | Pentane + Cyclohexane | 1 |
| A2 | Heptadecane | scission | Heptane + Decane | 1 |
| A2 | Heptadecane | scission | 4-Methylheptane + Nonane | 1 |
| A2 | 7-Hexadecyne | scission | Hexane + Cis-decahydronaphthalene | 1 |
| A2 | 7-Hexadecyne | scission | Heptane + Cis-octahydro-1H-indene | 1 |
| A2 | 7-Hexadecyne | scission | Cis-decahydronaphthalene + Hexane | 1 |
| A2 | 8-Hexadecyne | scission | Hexane + Cis-decahydronaphthalene | 1 |
| A2 | 8-Hexadecyne | scission | Heptane + Cis-octahydro-1H-indene | 1 |
| A2 | 7-Hexadecyne | scission | 2-Methylpropane + 7-Pentylbicyclo[4.1.0]heptane | 1 |
| A2 | 7-Hexadecyne | scission | 2-Methylbutane + 7-Butylbicyclo[4.1.0]heptane | 1 |
| A2 | 7-Hexadecyne | scission | 4-Methylheptane + 1,6-Dimethylcyclohexene | 1 |
| A2 | 7-Hexadecyne | scission | 7-Butylbicyclo[4.1.0]heptane + 2-Methylbutane | 1 |
| A2 | 7-Hexadecyne | scission | 7-Pentylbicyclo[4.1.0]heptane + 2-Methylpropane | 1 |
| A2 | 8-Hexadecyne | scission | 2-Methylpropane + 7-Pentylbicyclo[4.1.0]heptane | 1 |
| A2 | 8-Hexadecyne | scission | 2-Methylbutane + 7-Butylbicyclo[4.1.0]heptane | 1 |
| A2 | 7-Pentadecyne | scission | Hexane + Cis-octahydro-1H-indene | 1 |
| A2 | 7-Pentadecyne | scission | Heptane + 1,6-Dimethylcyclohexene | 1 |
| A2 | 7-Pentadecyne | scission | Cis-octahydro-1H-indene + Hexane | 1 |
| A2 | 7-Pentadecyne | scission | 2-Methylpropane + 7-Butylbicyclo[4.1.0]heptane | 1 |
| A2 | 7-Pentadecyne | scission | 2-Methylbutane + Cis-decahydronaphthalene | 1 |
| A2 | 7-Pentadecyne | scission | Cis-decahydronaphthalene + 2-Methylbutane | 1 |
| A2 | 7-Pentadecyne | scission | 7-Butylbicyclo[4.1.0]heptane + 2-Methylpropane | 1 |
| A2 | Cis-1-(Cyclohexylmethyl)-4-methylcyclohexane | scission | Methylcyclohexane + Methylcyclohexane | 1 |

## Longest reaction chains (per condition)

| Condition | Length | Path |
|-----------|-------:|------|
| A1 | 6 | 4-Methyl-1,1'-biphenyl → 1-Cyclohexylheptene → Heptylcyclohexane → Hexylcyclohexane → Pentylcyclohexane → Butylcyclohexane |
| A2 | 6 | 7-Hexadecyne → 7-Pentadecyne → 1,13-Tetradecadiene → Hexylcyclohexane → Pentylcyclohexane → Butylcyclohexane |
| A3 | 10 | Eicosane → Nonadecane → Octadecane → Heptadecane → Hexadecane → Pentadecane → Tetradecane → Tridecane → Undecane → Decane |
| A4 | 6 | Nonadecane → Octadecane → Heptadecane → Pentadecane → Undecane → Decane |
| A5 | 6 | Heptadecane → Hexadecane → Pentadecane → Tetradecane → Tridecane → Nonane |
| B1 | 7 | 8-Hexadecyne → 7-Pentadecyne → 7-Tetradecyne → 5-Dodecyne → 5-Undecyne → Undecane → Decane |
| B2 | 6 | Octadecane → Heptadecane → Hexadecane → Pentadecane → Undecane → Decane |
| B3 | 7 | Heptadecane → Hexadecane → Pentadecane → Tetradecane → Tridecane → 3-Methyldecane → 3-Methyloctane |
| B4 | 6 | (1S-cis)-1,6-Dimethyl-4-(1-methylethyl)-1,2,3,4-tetrahydronaphthalene → 7-Pentadecyne → 1,13-Tetradecadiene → Hexylcyclohexane → Pentylcyclohexane → Butylcyclohexane |
| Bench-scale | 4 | 1,2,3,4-Tetrahydro-2,7-dimethyl-naphthalene → 1,2,3,4-Tetrahydro-6-methylnaphthalene → 2-Methyldecalin → Decahydronaphthalene |
| C1 | 4 | 1,2-Dimethyl-3-pentyl-4-propylcyclohexane → 1-Methyl-2-pentylcyclohexane → Pentylcyclohexane → Butylcyclohexane |
| C2 | 6 | 1,1,4,6-Tetramethyl-2,3-dihydro-1H-indene → 1,1,3-Trimethyl-2,3-dihydro-1H-indene → Cyclododecene → Hexylcyclohexane → Pentylcyclohexane → Butylcyclohexane |


---
*[[SAF_Reaction_Analysis_Plan]] · [[Sustainable Aviation Fuel]]*