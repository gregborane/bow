# BOW software 

A simulation chromatographic software. 

Very similar to [CADET](https://github.com/cadet/) in most aspects.
But way more inferior in terms of speed, optimisation and modularity.

The main objective is to have a quick and easily modifiable project. 

Developed in python to quickly implement isotherms, kinetics and solvers models.

Eventual port to golang will be envisaged for faster computation while keeping
easiness of implementation.

## Installation and use

Install from the checkout root with `python -m pip install .`. For development,
use `python -m pip install -e .`.

```python
from bow import Col_Simulation, Optimization
from bow.Col_Simulation.inputs.VarError import ErrorDetection
from bow.Optimization import main as optimization_main
```

Edit `experiments/VarInputs.py` to configure a simulation, then run
`python experiments/VarInputs.py` from the checkout root.

The path helpers resolve relative data and results paths from the checkout root
during development. After a wheel install they use the working directory at
import time. Set `BOW_PROJECT_ROOT` to an absolute BOW checkout path to override
this default.

## Current model support

BOW discovers models from their numeric filename prefix. A module being
discoverable does not necessarily mean that it is compatible with every
kinetic model. The runnable column pipeline currently uses pore kinetic models
3 and 4, spatial solvers 1 and 5, and the compatibility table below.

### 1. Inputs / Ouputs Builders

#### 1. Inputs

| Inputs Builders               | Implemented | GoLang |
|:------------------------------|:-----------:|:------:|
| Experimental parameters setup |      Y      |   N    |
| Dependent parameters          |      Y      |   N    |
| Error checks                  |      Y      |   N    |
| Template builders             |      Y      |   N    |

#### 2. Outputs

| Outputs Builders              | Implemented | GoLang |
|:------------------------------|:-----------:|:------:|
| Save InputFile                |      Y      |   N    |
| Save chromatogram             |      Y      |   N    |
| Save results table            |      Y      |   N    |

### 2. Isotherms

| Isotherms                                   | Implemented | GoLang |
|:--------------------------------------------|:-----------:|:------:|
| 1\. Linear                                  |      Y      |   N    |
| 2\. Langmuir                                |      Y      |   N    |
| 3\. Ion Exchange mass action                | Constitutive law | N |
| 4\. Steric mass action                      | Kinetic 3 | N |
| 5\. Steric mass action linear equation      | Kinetics 3, 4 | N |
| 6\. Interpolated isotherm                   | Kinetics 3, 4; callbacks required | N |
| 7\. Modified BET                            | Kinetic 4 | N |
| 8\. Bimodal isotherm                        | Constitutive law | N |
| 9\. Modified Langmuir / pore bilinear law   | Kinetics 3, 4 | N |
| 10\. Modified logarithmic model             | Constitutive law | N |
| 11\. Steric mass action linear pH           | Constitutive law | N |
| 12\. Hydrophobic interaction chromatography | Kinetic 3 | N |
| 13\. HIC polynomial                         | Constitutive law | N |

“Constitutive law” means that the original equation is available as a Python
module, but the current pore runner has no compatible forward/inverse adapter.
Models 1 and 2 work with kinetic models 3 and 4. Equilibrium binding mode
(`binding_equilibrium=True`) currently requires the `q_eq` and
`loading_jacobian` interface supplied by models 1 and 2.

### 3. Kinetics

| Kinetics                         | Implemented | GoLang |
|:---------------------------------|:-----------:|:------:|
| 1\. LDF q driving force          |      N      |   N    |
| 2\. LDF c driving force          |      N      |   N    |
| 3\. Pore diffusion c equilibrium |      Y      |   N    |
| 4\. Pore diffusion q equilibrium |      Y      |   N    |
| 5\. Two site pore diffusion      |      N      |   N    |
| 6\. LDF with kinetics            |      N      |   N    |

### 4. Solvers

| Solvers                                   | Implemented | GoLang |
|:------------------------------------------|:-----------:|:------:|
| Finite Difference Method                  |      Y      |   N    |
| Finite Volume Method                      |      N      |   N    |
| Finite Element Method                     |      N      |   N    |
| Orthogonal Collocation on Finite Elements |      N      |   N    |
| Weighted Essentially Non-Oscillatory (ID 5) | Y (WENO5 convection; FDM diffusion) | N |

Solver IDs 2–4 are reserved placeholder modules and cannot run because they do
not provide `SpatialOperators`. Solver 1 is the finite-difference backend.
Solver 5 implements WENO5 axial convection, uses lower-order boundary stencils,
and inherits axial/radial diffusion and particle operators from solver 1. It
requires `Nz >= 7`.

### 5. Software wise

| User Experience                           | Implemented | GoLang |
|:------------------------------------------|:-----------:|:------:|
| GUI                                       |      N      |   N    |
| Use a chosen file for inputs              |      N      |   N    |
| Use fail safe for inputs                  |      Y      |   N    |
| Use .json file for inputs                 |      N      |   N    |
| Custom save location for ouputs           |      Y      |   N    |
| Use fail safe location for ouputs         |      Y      |   N    |
| Custom format for output image            |      N      |   N    |
# bow
