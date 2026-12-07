# Cavity coupling calculator from analytical modes

This repository contains Python code for computing transverse-traceless (TT) gravitational-wave, axion, scalar, dark photon and millicharged dark matter coupling for ideal cylindrical, spherical, and rectangular cavities, using analytical expressions for cavity modes.

The implementation evaluates the directional coupling response of cavity eigenmodes to an incident gravitational wave by scanning over propagation angles $\beta$ and $\phi$, computing both GW polarization states (plus (parallel) and cross), or the coupling averaged over $\beta$ and $\phi$ for isotropically distributed scalar momenta or dark photon directions.

The code supports automatic mode normalization, parallel evaluation, and export of coupling maps in a standard format.

## Definitions of coupling coefficients
In the following expressions we define $\vec{E}_n(\vec{x})$ and $\vec{B}_n(\vec{x})$ the electric and magnetic field, respectively, for the cavity mode $n$. The cavity is taken to have a volume $V$ and have a homogeneous magnetic field in the $z$-direction $\vec{B} = B_0 \hat{z}$. Angles $\beta$ and $\phi$ are taken to represent the polar angles **towards which** a particular vector is pointing. In the code, a direction $(\beta, \phi)$ is the unit vector $(-\sin\beta \sin\phi, \, \sin\beta \cos\phi, \, \cos\beta)$, i.e. $\phi$ is measured from the $y$-axis rather than the $x$-axis.

### Axions
$$
    C_\mathrm{axion}= \frac{1}{B_0^2 V} \frac{ \left| \int \enspace \vec{E}_n(\vec{x}) \cdot \vec{B} \enspace  dV\right|^2}{\int |\vec{E}_n(\vec{x})| ^2 \enspace dV},
$$

where for the axion case $\beta$ and $\phi$ are not parameters, and only a single value of $C_\mathrm{axion}$ is computed.

### Gravitational waves in TT gauge

$$
    C_\mathrm{gw}^{+, \times} (\beta, \phi) = \frac{1}{B_0^2 V} \frac{ \left| \int \enspace \vec{E}_n(\vec{x}) \cdot \hat{j}^{\mathrm{+, \times}}_\mathrm{eff} (\vec{x}; \beta, \phi) \enspace dV \right|^2}{ \int |\vec{E}_n(\vec{x})|^2 \enspace dV},
$$

where 

$$
\hat{j}^\mathrm{+,\times}_\mathrm{eff} (\vec{x}; \beta, \phi) = \frac{\vec{j}^\mathrm{+,\times}_\mathrm{eff} (\vec{x}; \beta, \phi)}{\omega_0 h_{+, \times}} = e^{-i \vec{k}(\beta, \phi) \cdot \vec{x}} \vec{B}_{+, \times}(\beta, \phi),
$$

for $\vec{k}(\beta, \phi)$ describing the wave vector describing a gravitational wave propagating in the $\beta, \phi$ direction, and $\vec{B}_{+, \times}(\beta, \phi)$ defined as

$$
\vec{B}_{+} = (\vec{B} \cdot \hat{e}_2) \hat{e}_1 + (\vec{B} \cdot \hat{e}_1) \hat{e}_2,
$$

$$
\vec{B}_{\times} = -(\vec{B} \cdot \hat{e}_1) \hat{e}_1 + (\vec{B} \cdot \hat{e}_2) \hat{e}_2,
$$

Where $\hat{k}(\beta, \phi)$ is the unit vector of the direction of gravitational wave propagation, and $\hat{e}_1(\beta, \phi)$ and $\hat{e}_2(\beta, \phi)$ are perpendicular unit vectors, which define the plus and cross polarisations.

#### Total coupling to an unpolarised wave

For an unpolarised wave the plus and cross polarisations are uncorrelated and carry equal power, so their interference averages to zero and the couplings add:

$$
C_\mathrm{gw}(\beta, \phi) = C^{+}_\mathrm{gw}(\beta, \phi) + C^{\times}_\mathrm{gw}(\beta, \phi).
$$

Since the direction average is linear, $\langle C_\mathrm{gw} \rangle = \langle C^{+}_\mathrm{gw} \rangle + \langle C^{\times}_\mathrm{gw} \rangle$, which is the `mean` summary key (`mean_p + mean_c`).

### Dark photons

$$
    C_\mathrm{dp} (\beta, \phi) = \frac{1}{V} \frac{ \left| \int \enspace \vec{E}_n(\vec{x}) \cdot \hat{e}_A(\beta, \phi) \enspace  dV\right| ^2}{\int |\vec{E}_n(\vec{x})|^2 \enspace dV},
$$

where $\hat{e}_A(\beta, \phi)$ is the unit vector describing the polarisation direction of the vector field $A$, parametrised by polar angles $\beta$ and $\phi$. The script also computes the average over angles $\beta, \phi$ for an isotropic dark photon field.


### Scalars

$$
    C_\mathrm{scalar} (\beta, \phi) = \frac{1}{B_0^2 V} \frac{ \left| \int \enspace \vec{B}_n(\vec{x}) \cdot \vec{B} \enspace e^{i \vec{k} (\beta, \phi)\cdot \vec{x}} \enspace  dV\right|^2}{\int |\vec{B}_n(\vec{x})|^2 \enspace dV},
$$

where $\vec{k} (\beta, \phi)$ is the wave vector of the scalar particle. Then $\beta, \phi$ are averaged over for an isotropic momentum distribution. The phase term is important to include for scalars, because even for scalars constituting dark matter, the constant contribution from $e^{i \vec{k} (\beta, \phi) \cdot \vec{x}} \approx  1 + \vec{k} (\beta, \phi) \cdot \vec{x}$ leads to a 0 coupling.


### Millicharged dark matter

$$
    C_\mathrm{mDM} = \frac{1}{V} \frac{ \left| \int \enspace \vec{E}_n^{*}(\vec{x}) \cdot \hat{j}(\vec{x}) \enspace dV\right|^2}{\int |\vec{E}_n(\vec{x})|^2 \enspace dV},
$$

where $\hat{j}$ is the normalised effective current of millicharged dark matter in the background magnetic field, which follows the symmetric-gauge vector potential of the field,

$$
\hat{j}(\vec{x}) = \frac{\hat{B} \times (\vec{x} - \vec{x}_\mathrm{axis})}{\ell},
$$

with the magnet axis $\vec{x}_\mathrm{axis}$ assumed to pass through the cavity centre (coaxial magnet). The normalisation length is $\ell = R$ for cylindrical and spherical cavities and $\ell = \sqrt{ab}$ for rectangular cavities, following the conventions of [arXiv:2611.25846](https://arxiv.org/abs/2611.25846) and its accompanying code. As for axions, $\beta$ and $\phi$ are not parameters. The mDM signal oscillates at $\omega = 2 m_\phi$, so a mode of frequency $f$ probes $m_\phi = h f / 2$.


## Repository structure

```text
.
├── geometry/
│   ├── base.py
│   ├── cylindrical.py
│   ├── spherical.py
│   ├── rectangular.py
│   └── integration.py
├── modes/
│   ├── base.py
│   ├── cylindrical.py
│   ├── spherical.py
│   └── rectangular.py
├── coupling/
│   ├── coupling.py
│   ├── sources.py
│   └── utils.py
├── coupling_calculator.py  
├── results/                  # created locally; ignored by Git
├── requirements.txt
└── README.md
```

## Installation

Create a virtual environment and install dependencies:

```bash
python -m venv .venv
source .venv/bin/activate

pip install -r requirements.txt
```

On Windows PowerShell:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1

pip install -r requirements.txt
```

## Run examples

### Cylindrical cavity

Compute GW coupling for the TM010 mode:

```bash
python coupling_calculator.py \
    --geometry cylindrical \
    --mode TM010 \
    --R 0.05 \
    --L 0.05 \
    --source "gw" \
    --n-beta 151 \
    --n-phi 51 \
    --n-processes 8 \
    --output-dir results
```

### Spherical cavity

```bash
python coupling_calculator.py \
    --geometry spherical \
    --mode TM010 \
    --R 0.05 \
    --source "gw" \
    --n-beta 151 \
    --n-phi 51 \
    --n-processes 8
```

### Rectangular cavity

```bash
python coupling_calculator.py \
    --geometry rectangular \
    --mode TE101 \
    --a 0.10 \
    --b 0.05 \
    --c 0.08 \
    --source "gw" \
    --n-beta 151 \
    --n-phi 51 \
    --n-processes 8
```

### Millicharged dark matter

Millicharged dark matter couples to TE modes (e.g. `TE011` for a cylinder, `TE021`/`TE201` for a rectangular cavity) and computes a single value:

```bash
python coupling_calculator.py \
    --geometry cylindrical \
    --mode TE011 \
    --R 0.05 \
    --L 0.05 \
    --source "mdm"
```

## Parameters

### Geometry selection

```text
--geometry
```

Supported values:

* `cylindrical`
* `spherical`
* `rectangular`

### Source selection

```text
--source
```

Supported values:

* `gw`
* `dp`
* `axion`
* `scalar`
* `mdm`

**Axion** and **mDM** (millicharged dark matter) couplings only compute a single value. **GW** coupling averages over propagation direction. **DP** coupling (dark photon) averages over dark photon direction. **Scalar** coupling allows for an extra parameter --wavenumber, which takes in the wavenumber of the scalar in $\mathrm{m}^{-1}$, allowing for DM or non-DM scalar coupling calculations.

### Mode selection

```text
--mode TM010
```

Mode names follow standard cavity notation:

```text
TM010
TM011
TE101
...
```

Internally, cylindrical and spherical cavities evaluate both degenerate mode families automatically:

```text
TMa
TMb
```

while rectangular cavities evaluate a single mode family. Rectangular indices are $(m, n, p)$ along $(x, y, z)$: TM modes require $m, n \geq 1$, while TE modes require $p \geq 1$ and at least one of $m, n \geq 1$ (e.g. `TE021`, `TE201`).

### Geometry parameters

Cylindrical:

```text
--R radius [m]
--L cavity length [m]
```

Spherical:

```text
--R radius [m]
```

Rectangular:

```text
--a x-dimension [m]
--b y-dimension [m]
--c z-dimension [m]
```

### Simulation parameters

```text
--n-beta        Number of β samples
--n-phi         Number of φ samples
--n-processes   Number of parallel processes
```

## Output

Results are stored automatically into geometry-specific folders:

```text
results/
├── cylindrical/
│   └── TT_gauge_TM010_129.0000MHz.pkl
├── spherical/
│   └── TT_gauge_TM011_340.0000MHz.pkl
└── rectangular/
    └── TT_gauge_TE101_218.3000MHz.pkl
```

Filenames are prefixed by source: `TT_gauge_` for `gw`, `DP_` for `dp`, `axion_` for `axion`, `scalar_` for `scalar`, and `mDM_` for `mdm`.

Each output file is a pickled dictionary with two keys, `"results"` and `"summary"`:

- `"results"` is a pandas DataFrame holding the full scan (or, for axions, a single-row table).
- `"summary"` is a dictionary of scan-level mean/max coupling values.

The DataFrame columns and summary keys depend on `--source`:

**`gw`**

Columns:

```text
beta
phi
coupling_parallel
coupling_cross
```

Summary:

```text
mean_p, max_p    # mean/max of coupling_parallel
mean_c, max_c    # mean/max of coupling_cross
mean, max        # mean/max of the combined (parallel + cross) coupling
```

**`dp`** and **`scalar`**

Columns:

```text
beta
phi
coupling
```

Summary:

```text
mean, max        # mean/max of coupling over the beta/phi scan
```

**`axion`** and **`mdm`**

Columns:

```text
coupling          # single row
```

Summary:

```text
mean, max         # both equal to the single computed value
```

Additional metadata are stored in `DataFrame.attrs` (i.e. `data["results"].attrs`).

Common metadata:

```text
geometry
mode
frequency_mhz
mass_ev       # particle mass probed by the mode [eV]; not stored for gw (massless)
```

The mass follows from the mode angular frequency $\omega = 2\pi f$ and each source's dispersion relation (with $\hbar = c = 1$):

| Source | Relation | `mass_ev` |
|---|---|---|
| `axion`, `dp` | $\omega = m$ | $h f$ |
| `mdm` | $\omega = 2 m_\phi$ | $h f / 2$ |
| `scalar` | $\omega^2 = m^2 + k^2$ | $\sqrt{(hf)^2 - (\hbar c k)^2}$, with $k$ from `--wavenumber`; `NaN` if $c k > \omega$ |

`n_beta` and `n_phi` are also stored, but only for `gw` and `dp` sources.

For the `mdm` source:

```text
mdm_length    # normalisation length of the mDM current [m]
```

For rectangular cavities:

```text
a
b
c
```

For spherical cavities:
```text
R
```

For cylindrical cavities:
```text
R
L
```

### Loading the output

```python
import pickle

with open("results/cylindrical/TT_gauge_TM010_129.0000MHz.pkl", "rb") as f:
    data = pickle.load(f)

df = data["results"]           # pandas DataFrame with the full scan
summary = data["summary"]      # dict of mean/max coupling values
metadata = df.attrs            # geometry, mode, frequency_mhz, ...
```
