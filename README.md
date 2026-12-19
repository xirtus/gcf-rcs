# Gaussian Causal Fields and Response Cards

A research reference for querying **what a place does** in a game world. An oriented Gaussian describes the reach of a local feature in metres. A typed response card describes how that feature responds to state such as wetness. The same spatial description can guide a tire response, a material change or the allocation of a conserved quantity, with a distinct rule and authority for each channel.

The reference implements anisotropic support kernels, footprint-integrated sliding friction, and a bounded runoff handoff. The plots and data are reproduced from synthetic fixtures. They measure numerical behavior under controlled inputs.

```mermaid
flowchart LR
    G["Authored geometry and support ID"] --> Q["Eligible spatial kernels"]
    Q --> C["Typed response cards"]
    S["Wear and wetness state"] --> C
    C --> F["Integrated contact response"]
    C --> M["Material appearance"]
    G --> D["Graded bed and owned outlet"]
    D --> L["Conservative water ledger"]
    L --> S
```

The reference runs contact and drainage as independent experiments. The connection through wetness state shows how a game can couple them.

## Contact across a wet seam

![An oblique wet seam in a local friction map and a plot of sliding friction along a tire traverse. The 13 by 13 quadrature closely follows the dense reference, while point sampling produces a much deeper dip.](figures/contact.png)

The footprint crosses a synthetic wet seam with two overlapping roadbed patches. A third patch belongs to a bridge deck and is excluded by support ID. All three reductions use the same cards, wetness field, and 65 test positions. The footprint has principal scales of 0.19 m and 0.065 m and a 34° heading. The dense and coarse integrators use the same ±5σ square in the footprint's principal frame. The 3.5σ cutoff, where enabled, applies to the response patch kernels.

| Approximation | Samples per position | Mean absolute error against dense reference |
| --- | ---: | ---: |
| Footprint centre only | 1 | 0.030569 |
| Midpoint quadrature | 169 | 0.000185 |
| Midpoint quadrature with 3.5σ patch cutoff | 169 | 0.000202 |
| Dense midpoint quadrature | 9,409 | Reference |

Errors are in dimensionless sliding friction coefficient. This fixture isolates the error due to sampling a spatial response over a finite contact area. The difference between the last two approximations tests the additional cutoff for these particular kernels. The dense solution approximates the footprint integral. A production error budget needs convergence tests across patch scale, aspect ratio, seam sharpness and tire orientation. [Contact data](data/contact.csv) · [Summary](data/summary.json)

## Water from a road reach into a named receiver

![A water ledger shows rainfall partitioned into three regions for water on the road, queued at the outlet and accepted by the receiver. The adjacent plot shows floating-point closure within roughly 1.6 times 10 to the negative 16 cubic metres.](figures/runoff.png)

A discrete, one-way seven-cell reach receives 0.150 m³ of rain over 15 s with a 0.25 s step. Water leaves the last cell through an explicit outlet. At 45.25 s, the receiver holds its full 0.070 m³, the outlet retains 0.080 m³ and road storage is below 10⁻²⁴ m³. The maximum absolute ledger residual over all 181 ticks is 1.63 × 10⁻¹⁶ m³. The check accounts for every transfer in a bounded synthetic reach. [Runoff data](data/runoff.csv) · [Summary](data/summary.json)

## Field and card definitions

A patch lives in a support's two-dimensional local metric frame. Let **x** and **m** be position and centre in metres, **R** the rotation from principal axes to that frame, **Σ** the covariance in m², and *a* a nonnegative amplitude.

$$
\Sigma=R\,\operatorname{diag}(\sigma_1^2,\sigma_2^2)R^\mathsf{T},
\qquad
K(x)=a\exp\!\left[-\tfrac{1}{2}(x-m)^\mathsf{T}\Sigma^{-1}(x-m)\right].
$$

The integral of the full two-dimensional kernel is $a\,(2\pi)\sqrt{\det\Sigma}$. A dimensionless blend amplitude can make one patch more influential. An additive areal density instead normalizes the kernel integral and then scales it by the quantity assigned to that source. Local support IDs and masks define which contributors are eligible. An overpass and a creek bed can therefore share horizontal coordinates and retain independent contact and water responses.

Two full Gaussian weights have a closed-form overlap, useful for linear footprint queries and checks of numerical integration. Set $Q_i=\Sigma_i^{-1}$, $P=(Q_a+Q_b)^{-1}$ and $m_*=P(Q_am_a+Q_bm_b)$. Evaluating both original weights at the product centre gives the integrated product as $2\pi\sqrt{\det P}\,K_a(m_*)K_b(m_*)$. The product has mean $m_*$ and covariance $P$ when its integrated mass is positive. Eligibility masks, clipped supports, kernel cutoffs and nonlinear response curves change the integral. The contact experiment integrates the actual local response over the footprint. The optional hard cutoff introduces a discontinuity at its boundary. A production query can test a smooth compact taper against the same full-kernel reference and quantify the error at seams.

The reference card carries a name, dry and wet friction coefficients, and a positive transition exponent. Wetness $w$ is a dimensionless value in $[0,1]$.

$$
\mu_i(w)=\mu_{i,\text{dry}}+
\bigl(\mu_{i,\text{wet}}-\mu_{i,\text{dry}}\bigr)w^{\gamma_i},
\qquad
\mu(x,w)=\frac{\mu_0(w)+\sum_i K_i(x)\mu_i(w)}
{1+\sum_i K_i(x)}.
$$

The base card has unit weight in this example. More general intensive channels accept a configured nonnegative base weight and fall back to the base value at zero total weight. Evaluate the card at local state before aggregation. On a real road, one possible input is $w=\operatorname{clamp}(h/h_*,0,1)$ for film depth $h$ and a material response scale $h_*$. The contact experiment uses a prescribed wet band and independent synthetic coefficients. Film depth, pore saturation and ice coverage can be distinct state channels.

| Channel | Combination rule | Examples |
| --- | --- | --- |
| Intensive scalar | Normalize nonnegative weights within one eligible support | Friction coefficient, reflectance proxy, compaction fraction |
| Additive density | Sum unit-integral kernels scaled by explicit quantities | Deposited sediment per unit area |
| Extensive transfer | Allocate from a finite budget against receiver capacities and retain residual | Water volume at a culvert, sediment moved to a shoulder |
| Geometry and discrete ownership | Resolve through geometry, typed IDs and explicit connectivity | Collision support, road edge, bridge deck, outlet destination |

## Coupling to simulation

**Contact.** Resolve the contact support and its normal through the collision representation. Sample its typed response across the oriented footprint. With normalized nonnegative footprint pressure $p$, the effective coefficient is $\mu_{\rm eff}=\int p(x)\mu(x,w(x))\,dx$. The reference demonstrates the saturated sliding branch $F_t=-N\mu_{\rm eff}v_t/\lVert v_t\rVert$ at nonzero slip. It bounds the magnitude by normal load $N$ times the effective coefficient, and $F_t\cdot v_t\le0$. An engine can integrate this coefficient into its existing tire law or friction constraint. Static friction, transient tire dynamics, suspension and collision stay with the solver.

**Drainage.** Let $V_i$ be cell volume, $A$ cell area, and $z_i$ graded bed elevation. Head is $H_i=z_i+V_i/A$. The reference advances from old-state heads and limits downstream flux to a portion of $\min(V_i,\max(0,H_i-H_{i+1})A/2)$. An explicit terminal outlet queues water. For eligible receiver weights $w_i$ and capacities $C_i$, the one-pass allocation assigns up to $\min(C_i,Bw_i/\sum_j w_j)$ from budget $B$. Any remaining volume stays in the source or outlet queue. An unbound outlet keeps its pending volume, and a capacity-rejected share remains queued for a later pass.

**Road shape and rendering.** A practical integration starts with a signed metric corridor for the tread, shoulders, drainage and terrain transitions. Compile the same graded support to the contact and presentation meshes within declared error tolerances. Its height, slope and flow direction can supply response-card inputs. Embedded gravel can have local geometry and contact representation. Fine aggregate below the relevant contact or screen resolution can drive a filtered normal or roughness signal. Distribute sparse visual effects by the resulting water and material state. A renderer can use the same IDs for wet darkening and specular response. When normals, fitted kernels or imagery come from asset tooling, constrain metre-scale displacement, topology and drainage against an engine-owned terrain reference.

**Persistence and streaming.** A production checkpoint should identify the authored support and model version before applying stored compaction, rut depth, sediment and water. A tile can cache kernel candidates using bounded influence, with an overlap band sized to its largest legal footprint + cutoff reach. Disjoint tile owners coordinate transfers through explicit receipts. The reference supplies sample math and conservation tests. Baking, multithreaded determinism, runtime streaming, GPU execution, and interoperability between authoring tools remain integration work.

## Evidence from Foreplay and next experiments

The Python figures above are reproducible independently of Foreplay. In a separate **Foreplay development fixture**, a saved road was reopened in the native player before and after a controlled wear and rain application. A Rapier probe moved from 0.329784 m to 0.259804 m. Across 81 probe positions, the maximum disagreement between physics and cooked support height was 0.004 mm before and 0.005 mm after at the reported precision. A bound water receiver's probed depth moved from 2 mm to 6 mm. Those observations establish save/reload and shared support behavior for that fixture. The coefficients, terrain, rainfall and receiver in this repository's Python experiment are separate. [Foreplay road authoring discussion](https://github.com/xirtus/Foreplay/pull/4#issuecomment-7872547335) · [Foreplay water handoff discussion](https://github.com/xirtus/Foreplay/pull/4#issuecomment-7871250801) · [Neptune](https://github.com/xirtus/neptune/tree/v0.3.0)

- **Materials and handling.** Fit cards on held-out wet, dry and frozen surfaces against measured stopping distances and tire slip curves. Compare footprint queries against point sampling and a conventional material-ID baseline. Fix vehicle setup, input, speed, surface geometry and solver step.
- **Road form and persistence.** Compare repeated traversals on a held-out gravel profile with matched wetting conditions. Measure vertical contact error, rut volume, sediment balance and vehicle acceleration spectra. Check deformation changes in both render and physics across tile reload.
- **Water coupling.** Compare wetness bands, outlet arrival times and water balance across flatter grades, closed depressions, one-way outlets and explicitly connected receiver grids. Test repeated saturation and receiver backpressure against a separate shallow-water benchmark.
- **Rendering and reuse.** Compare baked material and lighting responses with a visual reference from matched cameras and lighting. Measure frame cost and storage with field evaluation, baked maps and hybrid LOD. Train and evaluate learned fitters on separate measured maps before accepting their inferred geometry or coefficients.

These are proposed validation tracks. The repository tests a controlled scalar friction model and a one-way water ledger. Extrapolation to new vehicle, terrain or fluid systems needs independent evidence.

## Reproduce

Python 3.11+ runs the experiments and tests with the standard library. The optional figure step uses [uv](https://docs.astral.sh/uv/) and pinned plotting dependencies.

```sh
python3 -m unittest discover -s tests -v
python3 -m gcf_rcs.demo --output data
uv run --python 3.12 --with-requirements requirements-figures.txt \
  python -m scripts.plot --data data --output figures
```

The tests check analytic products against dense numerical integration, footprint rotation and affine reproduction, stacked support exclusion, the dissipative sliding force, finite transfer capacity, downhill routing and the experiment's numerical controls. Browse the [reference implementation](gcf_rcs/reference.py), [experiments](gcf_rcs/demo.py), [figure code](scripts/plot.py) and [tests](tests/test_reference.py).

## Provenance and license

The typed field vocabulary comes from public 3JSE design and code. The application to road authoring and coupled surface state comes from the public Foreplay discussions. [3JSE field plan](https://github.com/xirtus/3JSE/blob/gaussian-causal-field/docs/GAUSSIAN_CAUSAL_FIELD_PLAN.md) · [3JSE response cards](https://github.com/xirtus/3JSE/blob/gaussian-causal-field/packages/field/src/responseCard.ts) · [Foreplay PR 4](https://github.com/xirtus/Foreplay/pull/4)

Oriented Gaussians and elliptical footprints have established uses in rendering, including EWA splatting and 3D Gaussian splatting. This reference investigates typed simulation queries with related spatial primitives. [Zwicker et al., EWA Splatting](https://dash.harvard.edu/entities/publication/73120378-88f6-6bd4-e053-0100007fdf3b) · [Kerbl et al., 3D Gaussian Splatting](https://repo-sam.inria.fr/fungraph/3d-gaussian-splatting/)

Original code, synthetic data, and generated figures are available under [MPL-2.0](LICENSE).
