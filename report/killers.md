# Project killers

A **project killer** is a physical problem that makes a design miss a necessary condition. We tested whether proposed machines could pay for holding the fuel, clearing exhaust and replacing fuel at the same operating point, then examined the components that survived. In the plain tandem mirror, opening the ends cleared the helium ash, the spent product of fusion, but the power balance with gradual refill missed its limit under the adverse assumptions.[^1] The table below lists the cheapest evidence for revisiting each problem.

Start a design review by drawing the machine at a single operating point. Mark where particles turn round, where electrical charge enters and leaves, where heat changes hands and where electricity crosses the plant boundary. Put each proposed saving on that drawing, along with any new loads.

In this chapter, a **host** is the geometry, field, plasma state and power balance on which a proposal depends. **Closed** means the stated family missed a necessary condition in our accounting. **Parked** leaves a specific question whose answer could justify another test. A **debt** is an unmet requirement. A verified calculation can still give a preliminary prediction for a machine.[^2]

## Mechanisms in design-review order

The numbers below identify mechanisms in the report index. Each threshold applies under the assumptions of its test, and some rows describe unmet requirements on open proposals. We distinguish project calculations and inputs from hand estimates and extrapolations.[^3]

![Figure A · How far each idea missed](figures/gap_scoreboard.svg)

**Figure A · How far each idea missed.** Each row shows the governing shortfall for that line, which may have other limits too.[^4] Rows run from largest to smallest by the lower end of each range, with dots for single values and bars for ranges. The passive mirror compares scattering distance with end length, and the ring chain assumes perfect heat sharing.[^5] Orange shows what the published point requires under the stated assumptions, including full helium arrival for the hot plugs and zero energy return for the beryllium implosion (T-388).[^6]

**Keeping fuel and losing ash.** The same end barriers can trap both fuel and cooled helium (5).[^7] At the same velocity, deuterium and helium respond almost alike to magnetic fields (12).[^8] An electric barrier at the end of the fuel column, called the plug, can run short of electrons where ions turn (1).[^9] Neighbouring tubes of plasma can swap places and drive the displacement further (2).[^10] Replacing escaping particles and balancing their charge costs power (6).[^11] Removing motion across the field alone can leave a particle with too little motion along the field to escape (17).[^12]

**Returning particles through bends.** Collisions scatter fast helium back into directions that lead to loss (3).[^13] Straight sections with strong fields can trap particles between them (14).[^14] Bends can spread fuel across the tube (4).[^15] A rotating return intended to remove cooler helium can lose hot helium faster (15).[^16]

**Holding the plasma.** Electron motion can reverse the stabilising effect predicted when a wave acts on ions alone (13).[^17] A compact plasma ring can lose heat too quickly (7).[^18] Shrinking particle orbits can weaken the plasma's resistance to tilting as a whole (8).[^19] Open escape paths can drain a magnetic trap before the fuel burns (9).[^20]

**Supplying fuel and repeating pulses.** Preparing enough nuclei with their spins aligned can exceed the available supply (10).[^21] That spin alignment can decay as particles cross the plasma (11).[^22] A pulse can spend too little time near peak compression or melt its wall (16).[^23]

|Mechanism|Evidence and standing|Lines affected|Cheapest evidence to reopen|
|---|---|---|---|
|5 · Ash inventory|The checked model with separate voltage and field peaks and only end losses gave 0.0523 ash against 0.05.[^7]|Plain tandem and proton–boron outlet|Show about 0.11–0.12 s⁻¹ extra selective removal or equivalent early escape on the tandem, including fuel, heat and current.[^24]|
|12 · Species overlap|Charge per mass agrees to about 0.6% for deuterium and fully stripped helium-4.[^8]|Resonant fuel return|Measure return across both thermal distributions and balance both inventories.|
|1 · Charge balance|The initial zero-fuel ceiling was reproduced at 227 A against 347 A required on the sampled profile.[^25]|Bouncing beam ions and split plugs|Supply negative charge along the flank or move the turning point.[^26] For the pocket, demonstrate an electron supply. Both conservative costs including upkeep (128 and 256 bins) and both limits extrapolated from 64, 128 and 256 bins must be at or below 120 MW. The absolute cost shift from 128 to 256 bins must be under 5%.[^27]|
|2 · Interchange|The preliminary pressure-weighted curvature integral was −3.80 MJ per pumped end and remains uncalculated for plain ends.[^28]|Pumped and plain ends|Show positive restoring work and stable displacement modes on one equilibrium.|
|6 · Current cost|Checked coincident ends need 396–722 MW before stabilisation and ash removal.[^11]|Plain and pumped ends, rotating ring|Balance current and heat including stabilisation and exhaust.[^29]|
|17 · Perpendicular cooling|At 3 T with fixed parallel energy, the verified ceiling for exit at 0.4 MeV is 67.5% against 70%.[^12]|Wave exhaust|Show parallel work or turning and enough actual exits.[^24]|
|3 · Scattering into escape paths|Preliminary loss at or above 1 MeV cost 20.6–20.9 percentage points of birth energy at 30 keV electron temperature, excluding prompt pocket losses.[^30]|Figure-eight|Halve that traced loss or demonstrate ≥85% retention.[^31]|
|14 · Guard pockets|With 15 T bends and a 30 keV plasma, 11.72 ± 0.35 points of alpha birth energy reached the wall at 1 MeV or above by 38 ms. The lower limit was 10.58 against 10 allowed.[^32]|Straight guards|Avoid trapping newly born alphas between the throats or return them to the fuel. Show at least 85% retention and at most 10 points of hot loss by direct trace.[^33]|
|4 · Bend spreading|Preliminary spread in the compensated return reached 0.20–0.33 m²/s.[^34]|Crossed and compensated returns|Resolve late transport below the recalculated allowance at operating rotation.|
|15 · Resonance onset|Verified fixed-energy spreading rose from 0.32 to 1.21 m²/s between 0.30 and 3.5 MeV at +140 kV/m.[^35]|Rotating return|Show that the exhaust removes enough cooled helium and has an upper energy cut-off that prevents it from removing hot fusion alphas.[^36]|
|13 · Wave force|Including electrons reversed all 106 apparent passes with rising amplitude in the verified sign check.[^17]|Radio-frequency stabilisation|Demonstrate a driven falling profile, restoring work and acceptable leakage.[^37]|
|7 · Ring heat loss|Preliminary extrapolations for our 3 GW deuterium–tritium ring at fixed plasma-to-coil radius ratio put total-loss lifetime about 16.7–69.4 times short [Hoffman1993, p. 35, Fig. 10 and Table III].[^18]|Field-reversed ring and separate advanced-fuel shell|Measure energy confinement near each proposed size, density and field.|
|8 · Global tilt|The stretched ring missed 1% field error with 16–128 loops and depended on smoothing at 512.[^38]|Static and stretched rings|Price feasible coils, fit a sustained equilibrium and calculate displacement growth.|
|9 · Open orbits|Preliminary open bubble decay took 4.1–8.7 ion collision times.[^20]|Bubble and passive mirror train|Close escape routes or show adequate scattering within the end length.|
|10 · Supply|Preliminary fixed-plasma demand with 0.70 or 0.90 of returns realigned was 4.8–6.0 × 10²¹ aligned nuclei s⁻¹ per species.[^21]|Aligned fuel and separate deuterium cycle|Show 10²¹ s⁻¹ per species with at least two-thirds realigned, or one fill in a smooth field that stays strong.[^39]|
|11 · Spin loss|The prescribed field with local alignment gave a spin multiplier near unity by 20 µs.[^40]|Aligned field-reversed ring|Show sustained alignment through replenishment and return.[^41]|
|16 · Dwell and survival|Verified sodium shell dwell was 0.036 ms against 1.36 ms required for twice the stored energy at turnaround power.[^42]|Liners, dense lines and reversed-field pulses|Measure dwell, replenishment, survival and recovery on one repeatable pulse.|

## One machine, every load, each megawatt debited once

A tandem mirror holds a long column of hot fuel between magnetic constrictions at each end. Electrical charge concentrated near each end raises an electric barrier that holds back escaping ions. Lowering that barrier for long enough lets the column clear its burnt fuel. In the plain tandem, this pulsed purge kept ash under the limit. The largest extra load was heating the electrons. The particle beams supplied less heat as the end plugs emptied, and electrons carried energy out with the escaping fuel. The plant had to cover that heating deficit throughout the cycle.[^43]

The test index lists our calculations and their evidence status. Entries marked L keep their original standing without a fresh audit. We re-ran selected archived calculations at their original settings (T-378). The independent fuel-path check and the fast-helium inventory lay outside that individual replay list (T-279, T-362).[^44]

### The reference tandem

Our reference tandem mirror puts equal numbers of deuterium and tritium nuclei (D–T) in a 300 m central cell at 3 GW of fusion power, with a fuel density of 5 × 10¹⁹ m⁻³ and an ion temperature of 30 keV (T-350). Temperatures in keV give the thermal energy scale, and T after a field value means tesla. The field in the plasma was 1.25 T, and the narrowest magnetic section, the throat, was at 25 T.[^45]

The **mirror ratio R** is the local field divided by the central field. The **plug** is the end region that raises the electric potential. In a **coincident** end, that potential peaks at the magnetic throat; in a **separated** end, the electric peak sits downstream. Plug height x is the energy a singly charged ion needs to climb the barrier, in units of the ion temperature. We varied x and the electron temperature for each assumed κ, the number of additional net electron–ion pairs per incident beam atom.[^46] The model leaves the path for closing the beam current open.[^47] We replaced the earlier hand scaling with calculated fuel lifetimes.[^48]

|Case|Where the potential peaks|Extra pairs κ|Electron temperature, keV|x|Absorbed input before stabilisation, MW|
|---|---|---:|---:|---:|---:|
|P · coincident|At the throat, R = 20|0|41.8|2.68|396[^49]|
|S · separated, fewer extra pairs|Beyond the throat, R = 3.07|0.5|88.6|4.56|762[^50]|
|F · separated, more extra pairs|Beyond the throat, R = 3.07|1|95.4|4.50|896[^51]|

The throat case (P) is particularly generous. Its escaping fuel sees the electric rise at the high-field throat, while its beam inventory and radiation are priced in a low-field plug. Making both descriptions true requires an axial density profile that the calculation never produced. The downstream cases (S and F) put the electric peak at the same field used for those costs, up to rounding. On these hosts, the electron escape law lacks a trajectory check.[^52]

**Power flow through the plain tandem.** Start the drawing at 1.06 × 10²¹ reactions s⁻¹. By hand, that splits approximately into 2,403 MW in neutrons going to structures and the surrounding heat-collecting blanket, and 597 MW in alpha particles, the fast helium nuclei born in the plasma.[^53] For the electricity calculation we used the rounded fractions 0.8 and 0.2. Blanket multiplication acts on the neutron branch. On the charged branch, we follow early escapes to the ends, the energy transferred to the plasma as the alphas slow down, and the remaining energy carried out with cooled helium. The energy at the handover between fast and thermal helium cancels in the sum.[^54]

Keep separate heat boxes for ions and electrons, with collisions transferring heat between them. Beam power lost to friction can heat the electrons, and radiation from electron deflection and from gyration in the field leaves for the walls. Escaping particles finish at the end equipment. Potential energy transferred on the way to a collector must stay in the same balance as the work done by the electric field; electricity recovered there displaces heat available to the steam plant.[^55]

For absorbed input before stabilisation, add the beam power and each positive heating deficit. In case S, that is 185 MW of beam power and 577 MW of electron heating. The ions have a 338 MW surplus; the calculation assigns it zero sale value and leaves the cost of removing it open.[^56] If that surplus is dumped by losing more fuel, the electron voltage must be solved again. On case S, that route gave 2.83 MW of extra electron exhaust per MW removed and 1,770 MW absorbed, including the 50 MW stabilisation allowance (T-362).[^57]

Currents below are magnitudes summed over both ends unless stated per end. **Particle amperes** count one elementary charge per particle, whereas **charge amperes** multiply by each particle's charge state. In the steady reference calculation, all helium nuclei born in the plasma eventually leave carrying a total of 341 A of charge, including those that escape hot. Adding the unburnt fuel and the κ share of the beam current brings the electron currents in cases P, S and F to 1,990, 920 and 1,070 A. The extra work of climbing out of the plug for the beam electrons is charged once.[^58] The external circuit that would sustain κ remains unspecified.[^47]

### Which product pays for which losses?

Plasma gain Q is fusion power divided by the external power absorbed by the plasma. A plant buying electricity must also pay for conversion losses in its heating equipment. Below, MW refers to power on the stated energy balance and MWe to electricity. An **anchor** resists sideways displacement; its power allowance buys no demonstrated stability.[^59]

|Product|Condition tested|Allowance and boundary|
|---|---|---|
|H2 · Fission-multiplied neutron driver|Net electricity exported divided by purchases > 3, neutron heat multiplication at most 8|Below about 1,042.1 MW absorbed including the anchor[^60]|
|B4 · Lower multiplication|Purchases divided by gross electricity ≤ 0.25 at multiplication at most 6|Up to about 789.5 MW absorbed including the anchor[^61]|
|A5 · Steam supply|Steam heat sold divided by electricity bought at least 1.10|Beam efficiency 25%, other heating 40%, auxiliaries 150 MW[^62]|
|D3 · Tritium supply|Maintain both temperatures within 800 MW including 50 MW for the anchor|Projected surplus after replacing burnt tritium 35.3 kg per year[^63]|

After deducting a 50 MW anchor, the two electricity products leave about 992.1 MW and 739.5 MW respectively for other loads.[^64] We optimised the steam product separately, counting 90% of the neutron heat and 35% of the rest.[^62] The tritium surplus assumes a breeding ratio of 1.3 (tritium bred per tritium burnt) and 70% availability.[^63]

For H2 and B4 we assumed a thermal efficiency of 0.40 and a drive efficiency of 0.50.[^65] Multiplication, breeding and availability are inputs. We verified the arithmetic (T-350). The product projections remain preliminary, and we parked the on-site fission hybrid (D55).[^66] Each product could pass somewhere at κ ≤ 0.5 if thermal helium disposal were free.[^67] In case S with the anchor charged, only H2 passed, even when A5 was allowed its own optimum.[^56] With only natural axial exhaust, the helium test removes all of those conditional power passes.[^68]

### How one misplaced potential peak changed a family of results

An earlier pumped mirror collected ions in a dip in the end potential and removed them with a pump, with two competing accounts for the electrons. **Paired removal** assumed the pump took a local electron with each singly charged ion at a cost of 1.5 times the electron temperature. **Axial removal** sent the balancing electrons out along the field over a barrier recalculated at the new current.[^69] A radial pump still needs an electron route. The axial price is the working value until the local current path is shown.[^70]

In those earlier calculations, “after the 40 MW” meant that 40 MW of the external heating allowance at Q = 10 was unavailable to the central cell.[^71] That unreturned power was set aside outside the central heat balance, and no evidence established that it would run these plugs or scale to this bore.[^72] That reservation is separate from the later beam turnover law and from the anchor.

The central error lay in the condition used to decide whether a particle escapes. As a gyrating ion moves into a stronger magnetic field, it trades forward motion along the field for spinning motion around it, which can turn the ion round at a magnetic throat. The early lifetime calculation assumed the electric climb happened at that same throat. In the inherited geometry, however, the ion crossed a 50 T throat with zero electric rise and then climbed 113 kV in a field of only 3 T, starting from 10 T in the centre.[^73] Once past the throat, the field drops and much of the energy tied up in gyration converts back into forward motion available to climb the voltage. At just 7.2 keV above the electric barrier, every direction able to clear the throat could also clear the plug.[^74]

Pitch is the angle between a particle's velocity and the field. We divided speed and pitch into a mesh of cells and changed only the escape boundary, holding the background and plug potential fixed (T-277).[^75] On the finest grid common to both cases, the deuterium lifetime fell from 320 to 99.9 collision time units and the tritium lifetime from 285 to 85.1, with extrapolation giving 98.0 and 83.4 respectively.[^76] Independent tracking of randomly scattered paths using the same collision physics and escape conditions (T-279) gave 98.2 ± 0.15 and 83.9 ± 0.15.[^77] This verifies the loss calculation for those conditions. Time spent between the barriers by returning ions was omitted.[^78]

The [withdrawal table in dossier 02](dossiers/02_sloshing_pumped_tandem.md) traces how that shorter lifetime affected earlier results under the old charging rules (T-243 to T-266). Several entries in that table are unchecked hand estimates, and the preliminary short-cell cases still need their own pump and geometry calculations.[^79] In the low-density 300 m case, with 70% of alpha birth energy deposited in the plasma and 40 MW reserved, the nominal heat margin fell from +111 MW to −538 MW under the same convention (T-249, T-277).[^80]

The pump estimate itself also changed. Sampling across 144 groups (T-282) put the 113 kV rate at 0.0743 ± 0.0007 s⁻¹, above the former upper estimate of 0.0712 s⁻¹. The apparent large increases at higher voltage in the earlier calculation (T-280) came from sampling error.[^81] The implemented sampler is verified statistically, and the physics remains preliminary.[^82]

## Why the fuel trap also holds thermal helium

At the same position and velocity, a deuteron (the nucleus of deuterium) and a fully stripped helium-4 nucleus experience nearly the same magnetic acceleration. Their charge-to-mass ratios agree to about 0.6%.[^83] Near a turning point, even a small difference can decide which particle escapes. At the same temperature, the heavier helium typically moves more slowly. Its double electrical charge gives it twice the energy barrier across the same rise in electric potential.[^84]

The deep electric plugs tested here strongly retain thermal helium. How long each species stays depends on where and how it enters, how collisions refill escaping paths, and which other exits are available.[^85] An exhaust has to clear the ash and pay for the fuel it takes along.

### The earlier warning from proton–boron

The open proton–boron mirror was intended to extract energy from fast helium using waves and pass useful power back to the fuel. On a power-flow diagram of that machine, route the helium birth stream first into the waves, then track the wave power separately into useful fuel heating, unwanted absorption and leakage. Send the remaining particle energy to the end equipment. On the input side, include replacement fuel, the power needed to hold up the barriers, and the heat carried off by balancing electrons. A helium ion removed too early takes potential wave energy out with it. Slow helium left behind lowers the useful wave share.[^86]

For waves acting down to 0.05 MeV, the hand balance required helium below 0.75 MeV to leave within 10–14 ms. In that estimate, the calculated wave share fell from 70% at 10 ms to 47% at 30 ms. In this proposal, removal had to favour helium over fuel by a factor of 3 × 10³–10⁴.[^87]

A resonant kick beyond the throat was meant to stop helium from returning. The initial collisionless calculation missed how fast ordinary electrical scattering would feed fuel into the same pump. The preliminary scattering test found similar fuel drainage with the radio-frequency field switched off.[^88] A later correction placed random changes of direction on the full sphere of possible directions, and the earlier flat-angle calculation is withdrawn.[^89] With a 300 m cell, a 6 m barrier and trapped density capped at 0.3 of passing density, the corrected calculation (T-127) gave a fuel drain time of 19.5 s on the best qualifying grid row and 28 s when interpolated to the limit.[^90]

At a 300 m cell length, these preliminary pump-only drain times fell short of the 75–280 s required for ignition (where internal heating sustains the burn). At 1,000 m, the interpolated time reached about 93 s, inside the low end of that range.[^91] A plant buying heating power has a different break-even condition. Both cell lengths still needed a selective helium outlet and a receiver to put the wave power into the fuel. We closed this route on those grounds (D20–21).[^92]

### How much helium fits in the D–T column?

Let b be the number of alpha births per resident fuel ion per second, Pₕ the fraction that slows down to the chosen thermal handover energy, and τ the mean time from that handover to escape. For a steady source feeding a dilute population, the thermal helium inventory relative to the fuel is **c = b Pₕ τ**, counting particles. The fast helium population also occupies the machine during part of its slowing time.[^93]

We used b = 0.00835 s⁻¹, a handover energy of 45 keV, and initially Pₕ ≈ 0.73 (T-362). An allowance of 5% thermal helium then gives about 8.17 s for axial escape.[^94] The calculation injects ions equally in all directions at the handover energy and follows their diffusion in speed and pitch until they can cross the throat and potential barrier. Averaging the axial escape times over the particles entering the thermal population gives the source-weighted mean time to first exit. The late exponential decay of an initially filled trap provides a separate check.[^95]

|Case|Thermal helium mean lifetime, axial loss only|Largest handover fraction allowed|Fraction of all births that must leave fast|Extra selective removal rate using the later handover|
|---|---:|---:|---:|---:|
|P|85.1 s|0.0704|0.930|0.116 s⁻¹[^96]|
|S|2,250 s|0.00266|0.9973|0.122 s⁻¹[^97]|
|F|1,990 s|0.00300|0.9970|0.121 s⁻¹[^98]|

|Case|Fraction reaching handover|Fast helium as a share of fuel|
|---|---:|---:|
|P|0.767|2.25%[^99]|
|S|0.730|3.55%[^100]|
|F|0.725|3.67%[^101]|

We tracked fast particles down to the handover energy in a separate calculation.[^102] Refining the slowing steps tested the fast-helium inventory and the energy balance. The change in handover fraction was reported separately, without an acceptance tolerance.[^103] The optimisation kept the older handover estimate across its scan.[^104]

**Scope of the debt.** The numerical checks verify a trace-ion calculation, in which the test helium responds to the background without altering it. Large calculated inventories indicate a shortfall because abundant helium would alter the background. The physical prediction is preliminary: it omits scattering of helium by hot electrons, escape across the field, and the effect of a finite orbit reaching a boundary.[^85] The fusion power lost when fast helium displaces fuel remains uncalculated.[^105] In closing the plain tandem (D58), we considered a hand estimate of about 49 s for radial removal acting in parallel. Even granting that, the extra removal required is about 0.096, 0.101 and 0.100 s⁻¹ respectively.[^106] A measured radial exhaust could change the balance. It needs a fuel loss, a return current and a heat flux attached.

### Lowering the plug until natural exhaust works

The original search began at a plug height of x = 2.[^48] We extended the fuel calculation below that value (T-362) to find where natural axial loss could keep up. The estimated axial-only caps were x = 1.657 for a coincident end and 1.985 for a separated end.[^107] The separated result sat close enough to the search boundary to warrant an independent calculation.

In the original grid, a cell was marked either alive or empty according to its centre, approximating the smooth boundary between trapped and escaping trajectories by steps. We rebuilt the separated case at x = 2 independently (T-376),[^7] first reproducing that rule and then cutting cells at the mathematical escape boundary. For a spherical escape boundary we checked against a known solution. Outflow per injected particle agreed with unity to within 7 × 10⁻¹⁰.[^108]

At separated x = 2, the original axial lifetime estimate was 8.4454 s. On the finest grid, the midpoint rule gave 8.5623 s and the cut-cell average gave 8.562164 s. Averaging across cut cells gave an ash fraction of 0.0523. We corrected the averaging interval (T-381) and left the midpoint and staircase results unchanged.[^109] The allowance here was 8.18 s using Pₕ = 0.732.[^110] The miss is resolved against grid error. The new calculation kept the same collision and loss assumptions, checked this boundary point, and left the other cap estimates in place.[^111]

In a separate calculation (T-376), we repriced the existing tighter coincident cap.[^112] Rechecking x = 1.67912 gave a minimum input of 1,281 MW.[^113] At x = 1.65740, that minimum rose to about **1,326.4 MW**, already 284 MW above the most permissive product limit with a free anchor.[^114] The separated minimum was 1,600 MW.[^115] Both minima occur at the electron temperature floor of 30 keV and κ = 0. The steam ratios peak at different temperatures and also miss.[^116] No beam validation covers this extension below x = 2.[^117]

A small amount of extra helium loss could admit the separated boundary point. The deep plugs with attractive power balances need much stronger selectivity between helium and fuel.[^118]

### Two tests for an exhaust proposal

**Burn and price.** Let d be the rate of all unburnt fuel nuclei leaving per resident fuel ion per second, μ the total removal rate per thermal helium ion, and Σ = μ/d the resulting selectivity. Let fᵦ be the fraction of supplied fuel that burns. Each fusion reaction consumes a pair of fuel nuclei. The unchecked steady hand balance gives

> fᵦ / (1 − fᵦ) = 2cΣ / Pₕ ≤ 0.1Σ / Pₕ at the 5% thermal ash limit.[^119]

At unchanged burn, the required total selectivities on cases P, S and F are 1.59, 7.12 and 6.57 respectively.[^120] Those figures cover all exits combined. An added pump changes d and therefore changes the burn fraction. A high helium throughput bought by discarding fuel can meet the impurity limit and exceed the available heating power.

For the price law, **Eₚ** is the mean energy debit in keV for one escaping unburnt fuel ion and its balancing electron, weighted by their outward flow. At the ash cap, the unchecked hand estimate of gross unburnt fuel and electron loss on P, S and F is **(2.62 / 2.49 / 2.47) × Eₚ / Σ** MW respectively. Below the cap, this expression is a lower bound at fixed total selectivity and handover fraction.[^121] A returned particle, a neutral atom exchanged for an ion, or a collector delivering electricity needs an explicit credit in the balance before claiming a net saving.[^122]

For the added channel alone, **σ** is its fractional helium removal rate divided by its fractional fuel loss rate. On case P at σ = 1, hand estimates of total absorbed input were 563–747 MW with local pairing and 1,040–1,110 MW with axial electrons. Both ranges include stabilisation and exclude pump drive, parallel conduction and extra fast losses.[^123]

**Velocity selection.** Suppose all species have equal-temperature Maxwellian distributions (the equilibrium spread of velocities about the same mean) and each velocity has the same non-negative probability of collection regardless of species. The ratio of collected fractions is then a weighted average of the ratio of the normalised velocity distributions. That ratio peaks at zero relative speed. Using integer masses, even an arbitrarily narrow cut there gives at most **2.83 against deuterium and 1.54 against tritium** when all velocity components are available. Selecting on one velocity component gives a peak-density ratio equal to the square root of the mass ratio: 1.41 against deuterium and 1.15 against tritium.[^124]

Species-dependent orbits, depletion and collisional replenishment can invalidate this hand bound. Even excellent enrichment can accompany negligible throughput.

### Selecting by resonance

A resonant wave delivers repeated kicks at a frequency that the moving particle sees in step with its gyration. A scheme that returns outgoing deuterium to the trap has to leave helium alone. Their nearly identical gyration frequencies make that separation difficult across the spread of speeds and angles in a thermal outflow. The frequency shift caused by motion along the wave would have to separate the actual distributions.[^125]

Turning particles round near the escape boundary carries a further penalty: a returned ion can come straight back to the same wave. Simple reversal (T-350) produced 100–340 returns per net loss. That reversal calculation was under-resolved, with a factor of 2 change in lifetime between grids at the finer grid's solution.[^126] A deeper change in direction reduced repeated encounters. The shallow reflector remains an open requirement. At separated x = 2, simple reversal on mesh 1 required a deuteron return probability of 0.997 per crossing to hold fuel for 78 s.[^127] No wave calculation has delivered that return probability with the required discrimination.[^128]

Fast helium might excite waves that eject it from the trap. We counted natural escapes before thermal handover (T-360) and granted perfect escape on first contact with a resonance growing fast enough to cover wave leakage.[^129] This gives a verified upper bound for the sampled spectrum in the model. A different treatment of hot electrons damped the fastest waves on cases S and F.[^130] Delivery of that escape remains preliminary.

The early escape target of 0.70 proved too low.[^131] Wave width is the range of particle states treated as resonant. For the sampled spectrum at the calculated resonance widths, the escape bounds were 0.83, 0.92 and 0.88 on P, S and F. Doubling those widths raised the bounds to 0.89, 0.98 and 0.93. All miss their respective inventory requirements.[^24] Only after adding the allowance and the largest grid shift across the variants did the bound on S reach 0.9978, just above the 0.9973 requirement (the earlier comparison used 0.998). The more extreme variant marked almost the entire grid as in contact and fell outside the useful range of the calculation.[^132] We parked the proposed calculation of successive wave encounters (D54).[^133]

We tested a shallow separated plug (T-364) at x = 2 with the assumed fuel return lifetime capped at 78 s.[^134] The target was for 0.88 of births to escape at or above 150 keV. For the sampled spectrum, counting natural escapes and granting immediate exit on contact with any valid wave gave a padded upper bound of 0.978. Restricting the waves to those growing fast enough to offset leakage lowered that bound to 0.921, and applying the absorption cuts lowered it to 0.649.[^135] For each wave, the calculation summed the positive local power absorbed by deuterium, tritium and electrons. Electrons had to take at least 65% of that sum and the two fuel species together under 20%. Where absorption was resolved, those cuts jointly required over 80% for electrons. Even allowing external wave return, the corrected fine-grid upper bound on the fraction of births escaping at or above 150 keV reached only 0.745 after allowances, against 0.88 required (T-387). We verified this discrete screen for the sampled wave modes on the two grids.[^136] Delivered heating remains unproved.[^137]

### Selecting by energy

Removing helium late would preserve most of its heating. Near thermal energies, the common-velocity bound limits separation. At higher energies, the direction of the kick becomes critical. Extracting only energy perpendicular to the field leaves the parallel energy unchanged. We used isotropic 3,520 keV births on the 3 T escape surface (T-355, using T-291). At fixed parallel energy, leaving at or above 0.4 MeV then requires at least 371 keV of motion along the field at birth. At most 67.5% could qualify, against this proposal’s 70% mark.[^138]

An Alfvén wave (a disturbance carried by magnetic tension) was proposed to turn particles earlier. At the top of the proposed frequency band on case S, including thermal motion raised the minimum resonant energy from 1.14 MeV to 1.51 or 1.73 MeV for the wave scales tested. Only 17% or 11% of an isotropic population at 2.2 MeV then had enough parallel speed.[^139] We checked wave propagation and access (T-364). Fuel ions also absorbed wave power through their motion along the field.[^140] We parked both the shallow-plug follow-up and the Alfvén proposal with turning and exhaust still undemonstrated (D54).[^141]

A rotating figure-eight return offered a particularly clear test. A particle can meet successive bends in step with its rotation across the tube. That condition fixes its speed *along* the field. Every faster isotropic population still contains suitable angles. The resonance therefore has a lower onset and lacks the upper cut-off needed to protect hot births.[^142]

At an applied radial electric field of +140 kV/m, the computed spreading coefficient was 0.32 ± 0.06 m²/s at 0.30 MeV and 1.21 ± 0.07 m²/s at 3.5 MeV.[^16] We verified this fixed-energy screen in a prescribed field and reproduced the result (T-344, T-378). Halving the spatial step kept the same energy ordering within sampling noise.[^143] The further estimate that 83–90% leave above 0.6 MeV extrapolates 5 ms of spreading out to seconds and changes the tube radius. It illustrates the danger of losing hot helium first. It cannot supply a measured residence time.[^144] We closed the tested rotating sieve (D53).[^145]

### Selecting by place

A dip in the electric potential could concentrate slow particles within reach of a pump. The slow drain failed even under a generous hand estimate of the trapped population. On case P, with 18 m at each end at eight times the central field, the local bleed rate was 0.8 s⁻¹ against 6.75 s⁻¹ needed. Across the whole thermal helium inventory, it removed 0.0138 s⁻¹ against 0.116 s⁻¹ needed. The pump therefore needed **6.75/0.8 times** the assumed local bleed.[^146]

We ruled out the slow drain at that field (D58). A separate magnetic shelf at zero bias with full electron supply also failed, leaving a charge deficit of 0.18 against 0.005 allowed. Faster pumping, cold capture and a shelf with a separately solved voltage remain conditional on particle supply, charge balance and cost.[^147]

Swapping adjacent magnetic tubes could bring helium to an open edge. The hand requirement on case P was about 0.039 m²/s for uniform births. This proposal still needed a way to drive and regulate the exchange, including the electrons.[^70] An estimated mean escape time of about 106 s by collisional drift ruled out the flat disc, a plasma with uniform density across its full circular cross-section.[^148]

Closed returns ran into different obstacles. Particles trapped in a single bend exceeded the current allowance (T-365). The tested straight guards with a 15 T connector exceeded the hot-loss limit in the direct calculation (T-399). Total alpha energy retention remains unresolved.[^149] The rotating return calculation (T-344) computed spreading at fixed energy only, leaving thermal residence time unknown.[^150]

### Selecting by time

We compared instant refill with gradual refill in the throat case P (T-377). The one-end purge (A2) opened one end for 55 ms every 1.5 s. The two-end purge (C3) opened both ends for 129 ms every 5 s. The finite ramp restored plug density progressively over 55 ms.[^151] The calculation carried the surviving particle distribution through each switch, removed particles suddenly able to escape, replenished fuel and repeated until it reached a periodic state. It recalculated the electron voltage and heating deficits throughout the cycle.[^152] The speed-and-direction meshes ran from 112 × 160 to 224 × 320 cells and, for the C3 ramp alone, 448 × 640 cells.[^153]

**Instant refill.** Both purge patterns cleared the ash cap with instant refill.[^106] The clean calculation includes the anchor and omits the fast-particle penalty and extra discharge current. The adverse calculation includes both.[^154] The two-end purge stayed under the H2 limit of 1,042.1 MW in both cases, at 979 MW clean and 1,020 MW adverse. The corresponding one-end A2 control exceeded the limit even at 1,310 MW clean. Only gradual refill counted towards the decision.[^155] The original cycle averages carry stored fuel heat across the cycle without loss and use a 0.25 ms release with zero delay.[^156] For gradual refill, widening the release from 0.25 to 0.50 ms raised cycle-average input by about 0.67 MW on the finest C3 grid. On the coarse A2 grid, the increase was 2.5–2.9 MW across delays of zero and 0.50 ms.[^157]

**Power and ash limits.** A finite ramp had to keep peak ash ≤ 0.05 and input power below 1,042.1 MW under the adverse assumptions, including 50 MW for stabilisation, 20 MW of lost fast-particle heat and plug discharge.[^158] For C3, the first two meshes gave 1,028.7 and 1,038.8 MW, both under the limit.[^159] The power margin is allowable input minus calculated input. Doubling the refill levels from 8 to 16 shifted the coarse result by 0.45 MW.[^160]

The original test compared the changes from refining the grid and the refill levels against the *coarse* margins.[^161] On that rule, the two-end purge passed.[^162] The first refinement raised input by 10.1 MW, which was larger than the margin left at 1,038.8 MW on the intermediate mesh.[^163] We therefore treated the result as unresolved.[^164]

**After seeing those results and before running the third mesh**, we set a stricter rule.[^165] Power on the finest grid and both estimates of the zero-grid-spacing limit had to fall below the mark. The last grid change also had to be smaller than the remaining power margin. Peak ash and its extrapolated range had to stay within the cap, with the periodic solution converged.[^166]

|C3 finite ramp|Peak ash|Adverse cycle-average input, MW|
|---|---:|---:|
|Coarse|0.0426|1,028.7[^167]|
|Intermediate|0.0419|1,038.8[^168]|
|Finest|0.0416|1,043.2[^169]|
|Limit from measured convergence order|0.0412|1,046.8[^170]|
|Limit assuming first-order error|0.0413|1,047.7[^170]|

The finest mesh missed the limit by 1.1 MW. Both extrapolations also exceeded the ceiling. The two-end purge failed the deciding test.[^171] The last mesh resolved more fuel loss.[^160] **A threshold pass needs numerical movement smaller than the margin.** Both the archived original pass and the final miss are retained.[^172]

Opening the end exposes an occupied band of particle directions all at once. Matching the helium inventories at the start and end of the opening gave effective removal rates of 2.35 times the steady hand estimate for A2 and 2.21 times for finest C3.[^173] The predicted C3 peak was 0.065. The finest mesh gave 0.0416.[^174] Every timing tried kept the peak below 0.05.[^175]

That rush of escaping fuel cost more power. Across opening and refill, the A2 ramp lost 0.330 of the fuel inventory on the coarse grid and C3 lost 0.656 on the finest grid.[^176] During the A2 opening alone, the mean fuel current was 118 kA against 36.7 kA by hand.[^177] Even the clean A2 ramp added 716 MW of electron heating averaged over the cycle.[^178]

**The pulse power flow.** To build the pulse budget, add the excess fuel loss above the simulated closed state to the steady case P budget and replace the thermal helium terms in full. For electron current, add to the adjusted fuel current the charge from fast helium escaping before handover, the actual thermal helium outflow, and any plug discharge.[^179] Count one refill for each opened plug. The pair of plugs stored about 366.8 MJ, or about 183.4 MJ per plug, with a change of 157 MJ per opened end. An initial pricing attempt applied the pair's energy to each end, doubling refill and discharge; that error was caught before scoring.[^180] This is also why the separate steady turnover reference of 40 MW for both plugs must stay distinct from the earlier unreturned-power reservation.[^181]

**Heat carried away by balancing electrons.** Each escaping fuel ion needs balancing negative charge. The rush of fuel therefore adds to the electron heating bill.[^43] The decisive comparison uses total cycle power, including the heating needed to replace that escaping electron energy.[^182] Over opening and refill, we divide the electron exhaust energy above the closed reference by the gross number of elementary charges carried out by fuel and thermal helium, counting each fuel ion once and each thermal helium nucleus twice (only the energy has the reference subtracted).[^183] In the clean ramps, this gave about 148 keV per charge on coarse A2 and **152 keV per charge** on finest C3. The C3 excess was 2,220 MJ across both ends.[^184]

**Heating over the cycle.** The plant pays the positive electron heat deficit, including changes in beam heating and the closed part of the cycle. On finest C3, the increase above case P averaged 456 MW clean and 477 MW adverse. Under the filed convention, refill added 62.6 MW and the ion deficit added 50.2 MW, and normal beam demand fell by 12.7 MW.[^185] We repriced the saved cycles (T-381) by charging each instant’s ion heating deficit, including the change in energy stored in the fuel. During opening, slower ions escaped first and replacement fuel arrived hot. When that extra stored energy fell again, the heater was already off. Under this metering, the adverse C3 bill rose to **1,078.2 MW**, with extrapolations of 1,082.2 and 1,083.1 MW. The clean case passed with lossless carry-over. Instantaneous metering left it unresolved at 1,037.8 MW, with extrapolations of 1,041.8 and 1,042.7 MW. The instantaneous cost for the one-end purge remains withheld because it was too sensitive to the starting energy.[^186]

![Figure B · The two-end helium purge](figures/pulsed_purge.svg)

**Figure B · The two-end helium purge.** Opening both ends for 129 ms every 5 s and refilling over 55 ms kept peak helium below the limit (C3, T-377).[^187] On the finest grid the adverse case exceeded the 1,042.1 MW ceiling by 1.1 MW when stored fuel heat carried over without loss and by 36.1 MW when the heater paid each deficit as it arose (T-381).[^188] The measured-order extrapolation uses the changes between grids, and the first-order estimate assumes the error halves each time the grid spacing halves.[^189] The bars show the saving on beam power left of zero and the much larger extra electron heating as fuel and electrons escape together.[^190]

**Hardware per opened end.** On finest C3, each opened end faced a peak load of 137 GW, 1,530 MJ per pulse, and a peak return-rail charge current of 1,180 kA. These are the largest values across the release timings tested, including plug discharge.[^191]

The lower-multiplication and tritium products (B4 and D3) missed throughout.[^192] We closed the plain tandem on helium accumulation (D58). Reopening requires ash rate, fuel replacement and electron cost on one host.[^106]

## An electric plug needs charge and every ampere has a price

Current can balance at the terminals while a region inside the plasma runs short of electrons. The pumped end also had to meet beam-power and stability requirements.

### Building the potential with sloshing ions

The pumped end used a 3 T centre and a 25 T magnetic throat, or choke.[^26] A sloshing ion bounces between turning points and spends more time where its axial speed is low. A beam can therefore build a density peak. The design needed a single total beam current, summed over both ends, to support the densities at two fixed locations, or stations: the peak and the neighbouring depression. At the inner turn, electrons arriving along the field from the central cell could supply too little negative charge per unit volume.[^193]

At the inner turn (T-322), with scattering among beam ions included, the beam alone supplied 0.304 n₀ of positive charge in singly charged units. Connected electrons could supply at most 0.199 n₀, where n₀ is the central fuel density. The saved peak solution required 347 A. The ceiling was 227 A even with fuel removed and 193 A with trapped fuel held fixed.[^194] Allowing station tolerance still left a required current of 312 A.[^26] The replay reproduced the populations and initial ceiling (T-378, T-308). Doubling the orbit sample shifted the zero-fuel ceiling by −0.1 A.[^195] The replay excluded the subsequent search.

The search varied voltage between fixed stations, keeping each segment monotone with no reversal of slope.[^196] Each walk tested one trial voltage profile by sampling 4,096 particle paths.[^197] Station current estimates agreed within 10% on the validated candidates.[^198] At the inner turn, beam charge plus trapped fuel exceeded the connected electron supply by 0.117–0.129 n₀ on the four validation candidates and by 0.115–0.131 n₀ across all 28 walks in four searches, against 0.03 n₀ allowed. We reached the search limit without finding a charge-neutral solution. Other profiles remain possible.[^199]

A preliminary calculation (T-325) asked a stronger question on frozen profiles: whether *any* mixture of closed deuteron paths, each with non-negative population, could supply the missing density. Near the choke, the frozen fuel alone exceeded the electrons by up to 0.0479 n₀ against 0.005 allowed. Adding positive ions can only increase that excess. This proves the obstruction there for those backgrounds. Removing the trapped fuel clears that particular sign test. The separate beam search found no fit among the paths sampled. Its coverage was incomplete.[^200]

We closed the prescribed monotone family with those supplies (D46). Reopening requires a source of negative charge of order 0.1 n₀ across the 2.4–12 T flank, with its own losses and heat paid, or a layout that moves the inner turn off the flank.[^26] A separate verified charge fit (T-354) with trapped fuel needed both upstream electrons turning near the throat and ring electrons turning farther down the flank. Removing trapped fuel let the ring alone close the fit on the same selected profiles.[^201] Sustaining those electrons becomes the next question.

We withdrew the rejection of a pocket of trapped electrons just before the potential ridge (T-366). Its steady solver divided the conductance across each cell edge by the pitch-angle spacing twice, making the fill depend on the units. With trapped fuel, the pocket still cannot fill the upstream charge deficit.[^202] We rechecked the pocket (T-382) using the specified potential ridge and a doubled orbit basis, with no upstream electrons or trapped fuel. The 32-bin and 64-bin charge fits shared the same pocket population.[^203] The corrected calculation filled 37.5% of the available capacity overall and 52.2% in one spatial interval (bin 20). With upkeep free, the conservative power cost for both ends was 87.5 MW on 32 spatial bins and 95.2 MW on 64, a shift of 8.8%.[^204]

Charging for upkeep raised the conservative costs to 113.96 MW at 32 bins and 125.10 MW at 64 bins. At both resolutions, the least-cost fit used no pocket electrons once we charged for sustaining them. The limit tests whether the fit leaves room to run the pump calculation.[^205] Between those two grids, the cost crosses the 120 MW limit and shifts by 9.8%. Two further grid doublings (T-392) raised the cost to 215.53 and 342.09 MW, with the last step a rise of 58.7% and all four pricing variants above the limit.[^206] The coarse grids had averaged away opposite charge errors around the ridge, and the fit sets no physical width for the layer where particles turn, so the earlier two figures were under-resolved and no converged cost exists.[^207] The budget objection is unresolved with no demonstrated margin. To clear the budget objection in T-392, both conservative costs including upkeep (at 128 and 256 bins) and both limits extrapolated from 64, 128 and 256 bins had to be at or below 120 MW. The absolute cost shift from 128 to 256 bins also had to be under 5%.[^208] Reopening also requires a demonstrated electron source. The corrected rerun is verified, the supply physics remains preliminary, and the coupled pump calculation stays parked.[^209]

### The cost of each route out

**Power flow through the pumped end.** Split escaping fuel into direct loss past the plug and removal in the depression. Send the corresponding charge, including helium, through the specified electron route. Route beam supply to the turning population, frictional heating back to the electrons, radiation to the walls, and spent particles to the end equipment. Balance both heat reservoirs before allocating power to the pump and anchor. The pump's removal rate alone gives no actuator efficiency.[^210]

The **flare** is the expanding section from the magnetic throat to the potential depression. Lengthening it gives passing fuel more chance to scatter into the population being pumped. At 180 kV and 5 T, with fuel alone as scatterers and a 10 ms pump acting during trapped time, we found (T-298) an increase of 0.0198 ± 0.0007 s⁻¹ per metre of flare. Its quoted 99 ± 3 MW per metre is a local linear estimate whose uncertainty excludes systematic error.[^211] The replay reproduced the slope (T-378). The estimate remains preliminary because the refinement check again left convergence unresolved.[^212]

A flight-time check missed its tolerance.[^213] Adding the sloshing beam as a scatterer in the 6 m flare raised the rate by a factor of 1.16 ± 0.021 (T-302).[^214] The spatial check passed (T-303). The time-step bound was 2.84% against 2% requested.[^215]

We solved the separate heat balances with the resolved 6 m flare (T-301).[^216] The clean balance left 85 MW at 5 T and 254 MW at 3 T after the 40 MW reserve.[^217] These preliminary allowances inherit the pump assumptions. Earlier deep electron losses relied on extending a fit beyond a barrier of 7 electron temperatures. Later sampling (T-305) extended through 10 and supported the trend, with likely underestimated fit errors.[^218] At barrier ratio 7 and field ratio 0.3, the electron lifetime (T-287) was 0.219 of Cohen’s estimate for confinement behind the barrier [Cohen1980, p. 1428].[^219] The replay (T-378) reproduced this preliminary target and the refinement passed. Propagating both fits through the fixed 3 T budget remains outstanding.[^220] This correction belongs to the pumped geometries tested.[^52]

Equivalent peak support measures the time per injected ion credited towards filling the density peak. On the specified beam profile (T-304), even an ideally selective pump gave just 0.168 ± 0.003 s of equivalent peak support at an electron temperature of 24 keV.[^221] It needed 0.219 s. The implied 213 MW of beam power exceeded the 164 MW available in a separate minimum-input balance.[^222] The preliminary peak result reproduced exactly. A separate long-time check on residence in the dip depends on the run time limit and remains unreliable.[^223]

Removing the pump still leaves the plain tandem's beam current. At the coincident optimum (T-350), absorbed input rose from 396 MW at κ = 0 to 722 MW at κ = 1. Removing the generous credit for frictional heating raised those endpoints to 556 and 792 MW.[^224] The lowest price assigns essentially the entire beam to electron heating. A real outgoing beam retaining energy would change that balance.[^225]

### Paying for stability

**Interchange** is the sideways exchange of neighbouring tubes of plasma. In the wrong field curvature, it releases energy and drives the displacement further. We integrated the curvature weighted by pressure through the pumped end (T-300). A negative integral favours further displacement. The preliminary result was −3.80 MJ per end, or −3.74 MJ using the orbit-weighted beam. Removing the entire beam left −2.20 MJ per end. The model’s beam switch alone left a warm tail and gave −2.12 MJ per end.[^226] The unit measures the curvature integral. Converting it into a continuous electrical demand would require a displacement and a driven response.

The chosen restoring target per pumped end was four times the magnitude of the adverse contribution.[^227] Electrons connected along the field to a remote region would need to build enough pressure there to reverse the sign. At 30 keV, the generous uniform-fill bound was 0.179 MJ. The prescribed profile supplied 0.076 MJ against the particular restoring criterion of 15.2 MJ.[^228] Pressure was interpolated and the narrow-tube approximation was poor in the depression.[^229] The plain end still needs its own displacement calculation. No corresponding growth rate or restoring-work requirement was obtained there.[^230]

A radio-frequency anchor would use the average force exerted by a spatially varying oscillating field. The first calculation (T-346) counted ion motion alone. Adding electron motion (T-349) reversed the sign of all 106 apparent passes with a rising field amplitude. The sign check is verified. The 18 preliminary, conditional passes on falling profiles assume that the required field shape can be maintained.[^231] All 18 kept their identities when we aligned the wave phases before interpolation (T-387).[^232] We closed this anchor with copper walls (D53).[^145]

The **external quality factor** is angular frequency times stored wave energy divided by power leaking through external coupling. To stay within 100 MW, the best examples with closed and open field geometry needed at least 1,284,284 and 3.56 × 10⁶ respectively.[^37] Even the lower requirement exceeds the unchecked copper estimate of 1.3–2.0 × 10⁵.[^233] For the closed example, the stored energy was about 0.86 MJ at 21.7 MHz, giving a circulating scale of 118 TW.[^234] Of that circulating power, only what dissipates or leaks needs continuous replacement within the power budget. A different resonator still needs a driven field, the wall and antenna losses, and a calculation of restoring work on the displaced plasma.[^235]

## Fast-particle losses in curved returns

Joining the ends of straight tubes removes the direct route along a field line to an end plate. Curved connectors introduce a sideways drift of particle orbits. A compensating bend downstream can undo part of that displacement for a particle that traverses the whole circuit. A particle reflected part-way round may never see the compensation.[^236]

**Power flow through a linked return.** Route passing particles back into the next leg with their remaining energy. Split off births trapped in a bend, particles later scattered into trapped motion, and those whose orbits reach the side. Charge their energy at first exit. Transfer the energy already shed in slowing to electrons and ions. Add radiation from the arcs, power for rotation or extraction, and the cost of replacement fuel. A returning particle is internal circulation. There is no end-collector credit for that flow.[^237]

### A narrow loss band keeps refilling

A loss band is a range of directions leading to escape. In the figure-eight connector, it lay near the boundary between particles that pass through and particles reflected back. The verified orbit model (T-293) found 2.9% of alphas lost in 1 ms, including 87% of those born in the band.[^238] A design based on the initial loss alone would miss the cumulative effect. Collisions keep changing the pitch during slowing and keep supplying new arrivals.

It takes time for a drifting orbit to reach the wall. We replaced the constant loss rate (T-307) with a delay based on tracked orbits (T-311). That model tested whether successive visits add displacement, reverse sign at random, or reset (starting the next visit with no accumulated drift). It pooled repeated bounces, held birth radius fixed, and omitted radial electric fields and passing-orbit losses.[^239]

Slow particles often scattered clear before reaching the wall. Under the reset rule, 99.75% of visits below 1 MeV ended safely at 30 keV and 99.76% at 24 keV. Above 1 MeV, only 31–69% did. Across the three delay laws, exits from the loss band at or above 1 MeV cost 20.6–20.9 percentage points of birth energy at an electron temperature of 30 keV and 18.5–18.7 at 24 keV. These totals include exits above 3,600 keV and exclude the separate 0.924 point lost immediately by particles born in the pocket. Gross retention was unchanged.[^240] The replay (T-378) reproduced the archived lower endpoint at 30 keV and the associated resolution check.[^241]

The main delay laws gave preliminary retention of 75.4–77.1% at 30 keV and 77.5–79.3% at 24 keV. All missed the 80% continuation mark.[^31] One optimistic sensitivity reset the drift immediately on leaving the band. It reached 80.04 ± 0.07% at 24 keV and 77.9% at 30 keV. Even eliminating all losses below 1 MeV would leave at most 78.5% retention at 30 keV.[^242] We parked this connector (D47). Halving the traced loss above 1 MeV or demonstrating at least 85% retention would reopen it.[^31]

### Straight guards create a new pocket

Moving the turning points to straight high-field plateaux removed the original loss band. Between the guards, a lower-field connector became a magnetic well where particles bounce without reaching either straight leg. The trapped fast population (T-347) drifted out in about 0.1 ms.[^243]

In the 15 T bend, the model gave a particle a fresh 9.39% chance of capture each time it crossed into the trapped band. Finer pitch grids gave more crossings and higher loss. The rule missed the direct orbit traces. The replay (T-378) reproduced the archived result and the original refinement check, which left that pitch spacing fixed.[^244]

We replaced the chance per crossing with a rate per unit time spent in the band (T-385). Pitch refinement then passed and the final loss counts agreed. The model predicted losses too early on traces held out for testing.[^245] We planned to calibrate a delay model on straight-throat traces and test it blind at 2 MeV.[^246] A single dwell clock (T-390) and a bracket of two (T-394, after a first bracket rule proved impossible to calibrate, T-393) each failed on held-out traces before the blind check, both predicting more late loss than the direct traces show: 30.0% against 17.2% for the optimistic member of the bracket.[^247] In a direct trace (T-399), we followed the guiding centres of 8,192 fresh alphas with local collisions in a 30 keV plasma, with no radial electric field and no assumed capture rule. In this layout, the field was 15 T in the bend and 25 T at the throats.[^248] We counted a wall hit as soon as the outer edge of the alpha’s spiral touched the wall.[^249] **By 38 ms the hot loss exceeded the 10-point limit**.[^250] With a 0.10 m step at birth speed, alphas born trapped between the throats carried 8.47 percentage points of all alpha birth energy to the wall. The rest carried another 3.25 points. All 973 hits were at 2 MeV or above.[^251] Subtracting 3.21 standard errors left 10.58 points at the original step and 10.53 at half the step on the same births. Both lower limits exceeded 10 points. Neither exceeded the 15-point limit for 85% total retention.[^252] A third step of 0.025 m on the same births gave a lower limit of 10.58 points for hot loss at 38 ms (T-400).[^253] We left total retention unresolved and kept the figure-eight parked (D78).[^149]

### Thermal spreading, centring and winding space

We followed a thermal spread of velocities through the figure-eight (T-309) with an applied radial electric field of +60 kV/m. In the 10–20 ms interval, the radial spreading coefficients were 0.148 and 0.161 m²/s for deuterium and tritium.[^254] The result is verified for that prescribed field only. Shear (a change in rotation rate across the tube) remains untested there. We skipped this case in the replay (T-378) because it exceeded the time allowance.[^255]

We tested a different return (T-314) in which successive bends compensate locally. Without rotation, ions trapped in the connectors drifted straight to the wall. Rotation stopped that prompt loss and left fast passing particles carrying much of the spread. In the 10–20 ms interval at ±20 kV/m and with shear at 150 kV/m, spreading reached 0.20–0.33 m²/s against a parking line of 0.10 m²/s.[^256] These orbit estimates are preliminary. A few paths account for much of the spread, the original spatial refinement covered only the early interval, and the shear estimate lacks a reliable error bound.[^257] The replay (T-378) reproduced the base result. Halving the step for late deuterium transport at +20 kV/m gave agreement within sampling noise. That check covered only this case.[^258]

A geometrically closed circuit also has to fit inside the available aperture at pressure. Write a for the plasma radius here. The best common alignment (T-318) still left an axis offset of 0.256 a against 0.1 a allowed.[^259] Every tested shaped winding that produced the required magnetic well put the edge 6–25 cm outside the wall and needed 9.7–16.2 T of the six-pole shaping field at the winding radius.[^260] This is a deterministic leading-order calculation. The field with plasma pressure and the proposed coil geometry still requires solution.[^261] The tested counter-rotation also left growing displacement modes. We parked this return (D49) pending a magnetic well, current closure, coil clearance and centring on one equilibrium.[^262]

A later calculation (T-365) used short filled arcs and an approximate vacuum field. Several cases improved centring to 0.05–0.09 a with clearance. The current residual measures the fraction of the required balance left unmatched. Particles trapped within a single half-turn left residuals of 3.1–6.1% against 1% allowed. The numerical checks passed, the vacuum estimate remains preliminary, and we closed these filled arcs (D54).[^263] Under the revised rule (T-383), reversing the direction of travel preserved the arc classification, and all 21 main cases and 8 doubled checks still exceeded 1%.[^264]

### What the orbit controls establish

The [stellarator controls](dossiers/27_stellarator_controls.md) tested confinement in an idealised symmetric field [Landreman2022, preprint pp. 3–4, Figs. 5–6(a)] [Bader2021, abstract and preprint pp. 4–7, Eq. 1 and Fig. 3].[^265] A collision timing check remains open and thermal tritium missed its sampling rule.[^266] In a reconstructed field, tracking each full orbit and following its centre gave similar core exit counts over 1 ms without collisions. Which particles escaped remains unresolved under refinement, and long-term wall loss remains untested.[^267]

## Compact closed fields still need heat confinement, stability and fuel

A field-reversed configuration, or FRC, uses current in the plasma to reverse the axial magnetic field in the interior. The **separatrix** divides the closed magnetic surfaces from field lines leading out of the machine. A **null** is a point or ring where the field vanishes. Energy confinement time is stored thermal energy divided by the rate of heat loss. Elongation is plasma half-length divided by radius.

**Power flow through the closed plasma.** Start with heat deposited by the confined share of the alpha births. Carry prompt escapes and later orbit losses to the surrounding structures. Transfer heat between ions and electrons, send radiation to the wall, and take the remaining conducted heat across the separatrix. Include the hot volume occupied by the boundary layer in the available fuel volume. Supply current drive, stabilising beams and any heating deficit from the plant. The separate boundary-layer studies left the absolute heat flux unresolved. Profile shaping earns zero guaranteed reduction in this budget.[^268]

### Heat loss and tilt compete with orbit protection

For [our 3 GW D–T case](dossiers/13_frc_static_and_shell.md), keeping the plasma-to-coil radius ratio fixed, two preliminary extrapolations from hot deuterium in the Large s Experiment (LSX) put the total-loss lifetime about 16.7–69.4 times short, with verified arithmetic [Hoffman1993, p. 35, Fig. 10 and Table III].[^269] A heat measurement near the proposed scale would test the extrapolation. The ion leakage study stopped before validation (T-337).[^270]

We used a separate static Hill field (T-237), an analytic field inside an ellipsoid of radius 1 m and elongation 5. Ions and electrons were at 12 keV with five helium nuclei per hundred electrons.[^271] Increasing field strength shrinks the alpha orbit and improves the lower bound on deposited energy. It also shrinks the thermal ion orbits whose motion can help resist a bulk tilt of the whole plasma.[^272] The earlier pure-fuel deposition comparison gave way to a mixture with helium and separate slowing thresholds. At 3 T, that left deposition unresolved. At 3.5 T, the lower bound cleared the requirement.[^273]

The size measure S∗ expresses radius in ion skin depths, the length scale for the ion response to an electromagnetic disturbance. E is elongation. We obtained S∗/E = 20.9 at 3.5 T using the mixture at peak density. For comparison, one published beam simulation kept tilt small over the simulated interval at 4.3 [Groenewald2025, Figs. 4–7].[^274] That single case sets no stability threshold. This preliminary calculation (T-237) checked the available evidence. Tilt growth in the proposed plasma remains uncalculated.[^275]

We tested stretched ellipses (T-335). The verified size and alpha heating screens overlapped at elongations 23, 25 and 27. The specified fits with 16 to 128 coil loops missed the 1% field error limit. With 512 loops and the smoothing chosen away from the tips, the best error at the reserved tips was 1.15%. Four retrospective trials at other smoothing values passed at 0.86–1.00%. We parked this family (D59). The screen left the practicality and cost of such fine windings open. It would still take a pressure equilibrium, stability against displacement and enough heat confinement.[^276]

We tested hollow pressure profiles (T-334) in a separate equilibrium calculation. Low-field area means the share of the midplane where the field strength is at most 5% of the reference value. The calculation weighted isotropic births by pressure squared and counted those barred by angular momentum from reaching the throat. Passing this necessary access condition leaves actual escape open.[^277]

One pressure shape barred at least 90% of births at both elongations and left only 33% low-field area. Cases with at least 50% low-field area barred 56–87% of births.[^278] Only 12 of 16 branches met the numerical resolution checks. We closed the tested family (D51) under its stated wall and current-layer assumptions.[^279]

### The diamagnetic bubble and its shell

In a diamagnetic bubble, plasma pressure pushes most of the field out of the core. Draw the energy flow through the hot interior to the thin magnetised boundary, then divide it between particles that can reach open ends, particles scattered onto such paths, and heat crossing any proposed closed shell. The open bubble and the shell have different controlling losses.

For the non-rotating open bubble with deuterium–helium-3 or catalysed deuterium fuel, the original argument about a narrow escape cone through the axis was wrong. The important escaping paths were nearly field-aligned and mostly counter-rotating.[^280] A deflection time measures scattering through an angle of order one radian. The preliminary scattering calculation (T-136) with ions of a single energy found late decay times of 4.9–10.2 deflection times, equivalent to 4.1–8.7 ion collision times, against a requirement of 71–280 collision times across the advanced-fuel survey.[^281] The chaotic-orbit model continued to scatter particles after the prompt losses. Refill without collisions remains unmeasured.[^282]

Three qualifications govern how far that result travels.

- **Flow through the outlet.** The original coefficient 0.017 paired clean fusion power with an ash-bearing confinement requirement. For deuterium–helium-3 and an ion-scale outlet, the unchecked hand estimate now uses 0.0206 per GW, or 0.0269 per GW including fast-ion pressure. Multiply by fusion power in GW and mirror ratio, then divide by radius in ion gyroradii to estimate confinement time offered divided by confinement time required. A filled escape set supplies the same throat flux for regular and chaotic motion. There is no independent multiplier for regular flow.[^283]
- **Access through a reversed shell.** For 14.7 MeV protons at radius 1 m and field 5 T, the 0.11 m width represents enclosed flux. The model uses a separate length parameter of 0.222 m for shell thickness. The physical spacing depends on the field profile.[^284] In a separate 1 m, 3.5 T D–T example, an unchecked hand bound admits at most 1.93% of isotropic 3.5 MeV alpha births (the calculated share is 1.92%, rounded outward for the bound[^285]) through a necessary angular-momentum test for a uniform throat at the reference field and zero voltage. Actual loss can be zero. For the argument itself to guarantee zero access requires vanishing aperture or divergent throat field.[^286]
- **Heat through the shell.** For the 1 m, 5 T advanced-fuel shell with the shell sizing parameter set to 3.5, the extrapolated ratios of offered to required confinement time were 0.0021 for the LSX fit and 0.00085 for the diffusivity law, about 500–1,200 times short.[^287] The sizing parameter divides the shell length parameter by twice the thermal ion orbit radius.[^288] The earlier 200–500 range understated the spread.[^289] The energy fit appears in [Ryzhkov1999, p. 2]. The origin of the other assumed diffusivity law remains untraced. The primary LSX paper gives effective magnetic-flux diffusivity of 5 to 8 m²/s [Hoffman1993, p. 37].[^289] Our comparison puts that at 10–80 times classical resistive diffusion.[^289]

We closed the non-rotating open bubble for the two fuels tested (D28).[^290] The advanced-fuel shell remains parked pending a finite outlet, pressure balance and near-scale heat transport.[^291]

### The cost of rotation and alignment

**Power flow through a rotating annulus.** The bias circuit puts angular momentum into a rotating ring of fuel. Neutrons remove it at birth. Escaping fuel and helium remove it at the neck or collector. A stationary feed needs acceleration. Count the ordered energy carried away in the replacement torque, keep random heat separate, and identify the return circuit through both ends.[^292]

The rotating ring calculation (T-316) assumed negligible viscosity and charge exchange. A perfect helium filter gave a minimum of 146 MW with fuel held for at least 78 s.[^293] An ordinary absorbing face reached into the fuel distribution and raised the favourable torque estimate to 1,560–5,020 MW. Keeping the lifetime required refusing 98.5–99.8% of the additional fuel reaching the collector where the lifetime could be met.[^294] We parked stationary fuelling (D48). Reopening requires a specified exhaust rejecting at least 98.5% of the additional fuel and returning angular momentum, together with a powered bias-current path through both ends.[^29]

**Polarised fuel** has preferentially aligned nuclear spins. It offers an increased reaction rate if the source can deliver prepared nuclei and they keep their alignment until they burn. The spin multiplier compares the reaction rate with unaligned fuel under the same conditions. In a flow drawing, divide the exhaust between burnt and returning fuel. Route the returning stream through separation and realignment, add fresh nuclei, and count the preparation load on each pass. The preliminary population balance (T-333) left that power unpriced.[^295]

At fixed plasma conditions, with 0.70 or 0.90 of returns realigned, make-up plus realigned returns required 4.8–6.0 × 10²¹ prepared nuclei s⁻¹ **per species**. Holding fusion power at 3 GW instead gave 4.1–5.1 × 10²¹ nuclei s⁻¹ per species.[^296] For context, the reported deuterium input to a cooled polarised gas target was 4.6 × 10¹⁶ atoms s⁻¹ [Passchier1999, p. 2, §2]. The companion publication gives 3 × 10¹⁶ atoms s⁻¹ in two hyperfine states at the feed tube [Passchier1999PRL, p. 4989]. The reports leave this difference unexplained. At fixed plasma conditions, the gross count ratios are 105,000–130,000 and 160,000–200,000 respectively. Neither denominator measures delivery in a pure spin state.[^21] Even a perfect source with no in-plasma decay had to realign about 66% of returns for a spin multiplier of 1.25 and 88% for 1.4.[^297]

We followed full orbits and spins in the prescribed Hill field (T-331). Most of the reaction-rate advantage disappeared. With local alignment, the spin multiplier fell from 1.2351 ± 0.0017 at 0.1 µs to 1.0010 ± 0.0025 at 20 µs.[^22] The replay reproduced this result.[^298]

Adding a guide field to keep the field away from zero improved spin survival. At 1.5 T, half the external field, the spin multiplier (T-336) reached 1.377 ± 0.001 at 20 µs against 1.4 required.[^299] This was a kinematic test with the old plasma profiles. It leaves equilibrium and altered alpha paths unresolved.[^300] We also found (T-338) reversible changes in deuteron spin projection before a field reversal. Permanent loss requires something to disrupt the phase of that motion.[^301] We parked steady polarised fuel and closed the tested FRC remedy (D51).[^39]

The supply problem can also take the form of stored material. In the catalysed deuterium cycle, our hand estimate (D22) allows roughly 400 kg of tritium per GW of fusion for a store where tritium decays to helium-3.[^302] An earlier equilibrium estimate gives about 340 kg per GW at a production rate of about 19 kg per GW-year.[^303] Removing the tritium for use elsewhere changes the energy available to the cycle. Acceptance of the store remains open.[^302]

## Pulses must earn their dwell, recovery and wall life

**Power flow through a pulse.** The bank stores electrical drive energy, and a liner (a moving shell) compresses the fuel. Draw the energy store at three points: before charging, at peak compression, and after expansion. Follow the magnetic field energy and liner motion into compression, plasma heat and recoverable work. Send neutron heat to the blanket, send escaping charged particles and radiation to the end and side surfaces, and route the recovered drive energy back to the bank. Subtract the electricity needed to recharge the bank and repeat the shot, including replacement material. Keep three gains distinct: gain against initial plasma heat, gain against stored drive energy, and gain against net expenditure.[^304]

### A hot endpoint can be too short

Dwell is the time the compressed fuel spends near its useful peak state. The sodium liner (T-348) stored 1.68 GJ and returned 0.934 of the initial mechanical energy.[^305] The shell spent 0.036 ms within 10% of its minimum radius. At constant fusion power equal to the value at turnaround, producing a yield twice the stored energy would take 1.36 ms.[^306] Its gain was 0.067, and even the loss-free calculation gave 0.21.[^42] The verified reduced cycle never reached a gain of 2 within 5 GJ.[^307] Larger shots could pass that gain alone. The leading 204 GJ case used a lead–lithium liner. The sealed lead–lithium and sodium calculations reached peak temperatures of 29.7 and 6.02 keV and peak fusion powers of 3.05 PW and 2.48 TW respectively. The sealed lead–lithium gain of 6.77 dropped to 0.016 in a stress test with flux loss capped at 99%. In that calculation, the diffusion depth reached 171 times the minimum radius and the pressure reached 3,510 times the bulk modulus, outside the range of the approximations.[^308]

A compressed D–T FRC gives another example. We combined the 8.8 mm separatrix radius from the Axial FRC Compression column with the incoming liner speed of 2.5 km/s from the Merged FRC column (T-240) [Slough2012, NIAC Phase I, pp. 13–15, Eq. 4 and Fig. 7].[^309] We assumed one diameter transit at peak conditions, lasting 7.04 µs. At equal ion and electron temperatures of 7.5 keV, fusion yield divided by initial thermal inventory was 0.990; a gain of 10 needed 72.8 µs. Even assigning the entire temperature sum to the ions gave a ratio of 5.21 in the assumed interval.[^310] A thick liner could hold peak conditions longer [Slough2012, pp. 13–15]. We parked the tested transfer (D39).[^311] A time history of density, temperatures, volume, field and compression work could replace that preliminary plateau assumption.

### The wall and the bank

A train of passive mirrors relies on collisions to scatter particles and keep them from streaming straight out of the end. At 30 keV and 5 × 10¹⁹ m⁻³, the checked scattering lengths were 206 km for deuterium and 236 km for tritium, correcting earlier hand figures for a 50 m end.[^312] Raising the density of the column improves scattering and changes the load on the surrounding material.

In the [dense 10 keV cases](dossiers/11_passive_mirrors_and_dense_lines.md), heat conduction, electron deflection radiation and prompt alphas together exceeded the bare-wall melting criterion in all 36 cases by factors of 5.1–114, and no case met all hardware requirements (T-345).[^313] We closed the tested dense pulse family up to 5 GJ (D53).[^145]

In a double-ended theta pinch, a rising axial magnetic field squeezes the plasma, and ablation strips material from the heated piston face. For the reference piston, ignoring burn-through gave a driver gain of 8.97 with no recovery, 15.1 with 90% field recovery alone, and 16.2 with 90% recovery of both field energy and outgoing piston energy.[^314]

|Pulsed concept|Result|What limited it|
|---|---|---|
|Reference piston|Joint recovery gave **0.52** when confinement ended at burn-through.[^314]|The heated face lost material.|
|Heavier piston|Twenty times the mass survived with gains of 14.5 for 90% field recovery alone and 14.6 for joint recovery.|Volume, mixing and radiation remain unmodelled for 543 kg/m² of ablated deuterium per side.[^315]|
|Protective faces|The frozen face failed at gain 0.020.[^316]|The vapour option needs the fraction of radiation escaping sideways.[^317]|
|Polarised dense fills|No sampled stop passed all cuts and the leading side-wall case stored 40.1 GJ against 10 GJ allowed.[^318]|The screen excluded end losses and earlier stops remain unchecked.[^318]|
|Liquid jet|Yield divided by stored energy plus jet heating and field energy reached at most 0.60 in every apparent pass.[^319]|The result depends on the electrode current limit and remains open pending a drift estimate including the radial gradient of enclosed current.[^320]|
|Aligned magnetised liner|Collisional preheating lay outside the spin rule used.|Field directions along particle paths remain unknown (T-371).[^321]|

For the polarised dense fills, an unchecked hand estimate based on escaping alpha heat alone puts the ceiling near 6.85. The maximum gain subject to all limits remains open until earlier stopping times are checked.[^318] For the liquid jet, we still need to know whether the electrode limit covers jet current alone or total current.[^320]

Our separate pulsed-FRC bank example (T-369) assumes 50 MJ cycled at 10 Hz with no other electrical loads.[^322] If fusion produces 1% of the energy cycled and conversion returns 60% of that yield as electricity, break-even needs **99.4% drive recovery**.[^323] Here recovery means the share of the original electromagnetic drive energy returned to the bank. A matched pulse without fusion, or a circuit energy balance, would separate drive recovery from converted fusion energy.[^324] This is a lab sensitivity check and makes no claim about measured recovery on a particular machine.

### A pulsed reversed-field pinch just misses the gain target

A reversed-field pinch holds plasma with an internal current whose magnetic field reverses its axial direction near the outer edge. We proposed periodic dumps before helium reached 5%. The screen required a cycle gain of at least 10, field recovery of at most 90%, and a required energy confinement time no longer than 0.25 s.[^325]

Beta, β, is the ratio of plasma pressure to magnetic pressure. The poloidal field circles the plasma cross-section. The original alternatives (T-352) used either the volume average of squared field or the poloidal component at the boundary.[^326] The reference paper reports two betas based on volume-averaged thermal pressure: one uses the poloidal field at the boundary, and the other uses the **total field at the boundary** [Chapman2001, p. 205001-4 and Table I].[^327] The latter sets the field energy to recover in the revised calculation.

We used a spatially averaged cycle with radial field shapes described by Bessel functions (T-379). With full alpha deposition, 90% field recovery, 0.25 s energy confinement and total β = 0.154, the closest gain was 9.9769 at shape parameter 2.55. Matching the paper’s ratio of poloidal to total beta set the shape parameter to 2.78 and gave a gain of 9.70.[^328] Even a dump right at the ash cap, with resistive heating based on the square of the mean axial current, gave a ceiling of 9.9883.[^329] At shape parameter 2.55, a hand estimate puts the mean squared current for a force-free field about 3.5 times higher.[^329] This preliminary marginal miss lies inside model uncertainty. We stopped here.[^330]

## What survived and what would change the decision

**The end collector.** The aim is to slow outgoing ions against a voltage and return the work to the power bus. On case S, the fuel carried 349 A of the 920 A charge current across both ends.[^331] The verified first calculation split that current between the two ends, with a 2 m gap and 531 m² of collector area per end. The ion mixture could cross that gap without accumulated space charge holding it back.[^332]

In the A5 steam account on case S with the 50 MW anchor, the fuel-only ceiling at 403 kV was 141 MWe. Debiting 0.35 MW of saleable heat per MWe recovered gave a 66.4 MWe target at a conversion efficiency of ≥0.471. Charging the steam fraction on the full electrical work of the 403 kV stage, with residual ion energy still available as heat, raised the required efficiency to 0.639.[^333] Conversion remains preliminary. Measure net recovery including returning electrons and any electric barrier they form in the gap.[^334]

A direct electrical connection to the injector had a separate displacement target of 406 MWe. It could displace only the 185 MW beam load. We rejected that direct connection and kept the collector as a component (D54).[^335] It still needs exhaust from a working host.

**The broad linked mirror.** We checked two curves in Fig. 9 (T-340), both for the same steep pressure profile at different locations. Only the mirror midpoint passed calibration against the text [Qiu2026, Fig. 9 and adjacent text].[^336] There, the first non-zero marker near β = 3.0% already exceeds our displacement tolerance of 0.10 plasma radii. We parked our steep cases.[^337] The paper uses a half-radius criterion and reports a broad-profile point at 25% in the text. Applying our tighter tolerance still needs a broad-profile displacement curve.[^338]

**A vacuum well and too few surviving alphas.** Our first linked-mirror fits missed the 1% target for normal field error; the four leaders reached 1.59–1.97% in a wider diagnostic fit.[^339] They formed nested magnetic surfaces and missed the magnetic-well target.[^340] A well means the volume per unit magnetic flux falls towards the edge.[^341] We added well depth to the search and widened the range of bend shapes. At 90% of target flux, one coil set gave +0.794% against +0.20% required, and separate code confirmed the well at +0.770%.[^342] Stability under plasma pressure remains open.[^343] At 1.5 times the compact size, 58.3% of 2,048 fusion alphas stayed inside for 600 circuits without collisions. Survival stayed below 80% at every edge choice. The spread exceeded the allowed 2 percentage points, so prompt confinement remains unresolved.[^344] The traced tube missed the clearance allowance.[^345] We kept this family parked. We would search for fast-ion confinement and a well together, check the traced clearance at the chosen size, then test collisions and pressure.[^346] The published broad profile stays open.[^347]

**Heat storage in a levitated dipole.** On the floating magnet, assign shield heat to a hot reservoir and winding heat to a cold one. In our preliminary 3 GW, 2 h extrapolation from the preprint, nuclear heating scaled with fusion power and electrical plus conductive heating stayed at 2.3 kW [Simpson2026a, p. 15, Eqs. 22–24 and Table 3].[^348] The hot store needed 291 GJ, with 718 t of solid alloy in a partly liquid reservoir. Of the two cold-store estimates, 136 and 473 MJ, the smaller depends on extrapolated shielding.[^349] Space and suspended mass remain open.

The journal study of the floating magnet compares plants A and B. If refrigeration runs only during docking, it must remove an entire flight’s heat in that short interval. Size the refrigeration plant for that service rate and charge the electrical balance over the full cycle [Simpson2026b, Eq. 20].[^350]

#### What the published point requires

|Requirement|What the point allows|Ratio|Class|
|---|---|---|---|
|Plant A · at least 3.50234 m³ neon slush and 15.64128 m³ hot store|Gross core mass and circular volume|—|Meets both gross tests.[^351]|
|Plant B · at least 2.31425 m³ neon slush and 5.41185 m³ hot store|Gross core mass and circular volume|—|Meets both gross tests.[^351]|

We calculated these storage requirements for the stated operating points using the Table 9 heat loads over the stated flights, assuming 60% solid and full access to latent heat. As a sensitivity check, the literal Eq. 24 loads limit those volumes to 33.2 min for plant A and 32.3 min for plant B. Usable installed capacity remains open [Simpson2026b, Tables 3 and 9].[^351]

### Further components

**Other open components.** The independently supplied electron ring needs a converged power balance, and its coupled pump calculation remains parked.[^352] The polarisation probe needs the neutron response to spin orientation and retained alignment in the target.[^353] Piston vapour needs radiation escape data, the liquid jet needs a defined electrode current limit, and the aligned liner needs field histories.[^354] Removing heat by exchanging hot fuel for cold neutrals needs an ionisation rate and a host with helium exhaust.[^355]

## Sensitivity and missing measurements

The plain tandem grants full beam capture and drag return, free disposal of surplus ion heat, and no radial power debit.[^356] The pulsed purge fixes temperatures and replaces fuel instantly, charging only cold-feed energy for fuel supply; switch hardware is unpriced and stability during opening is untested.[^357] Both ends share one distribution per fuel species, with opposite directions along the field folded together.[^358] The rotating ring neglects viscosity and charge exchange.[^359] The pulsed reversed-field pinch assumes full alpha deposition and 90% field recovery.[^360] None of these models supplies a measurement of an integrated plant.

Refining a numerical grid tests how much the answer moves within the assumed physics; an omitted loss route can still shift the physical result. A closure error measures how closely the calculated inputs and outputs balance over a cycle.

- **Steady exhaust (T-376).** At separated x = 2, an axial-only ash fraction of 0.052331 against 0.05 is resolved within the boundary calculation. A lifetime 4.45% shorter would reverse that point.[^361] Measure radial helium loss together with the fuel carried out, balancing current and heat. The deeper plugs need much stronger removal.[^362]
- **Two-end purge (T-377).** With stored fuel heat carried across the cycle, the finest adverse C3 ramp missed by 1.1 MW and both extrapolations missed by about 5 MW. The last grid change was 4.46 MW.[^363] Metering each instant widened the adverse miss to 36.1 MW, with a last shift of 4.88 MW, and left the clean extrapolations on opposite sides of the mark.[^364] On the finest periodic cycle, the **thermal helium** particle imbalance was 0.25% of helium supplied and its energy residual was 0.37% of its energy outflow. Fuel replacement balances by construction. These closure checks give no error bar on plant power.[^365]
- **Pulsed reversed-field pinch.** The 0.2–4% shortfall lies within model uncertainty.[^330] A measured cycle would need the boundary field, stored energy, ash at dump and recovered work measured together.

Measure together which particles leave, their charge and energy, and the input needed to restore the same state.

[^1]: [findings/t377_pulsed_purge.md, lines 15–16](../findings/t377_pulsed_purge.md?plain=1#L15-L16), [findings/t377_pulsed_purge.md, line 73](../findings/t377_pulsed_purge.md?plain=1#L73), [findings/t377_pulsed_purge.md, line 83](../findings/t377_pulsed_purge.md?plain=1#L83), [findings/t377_pulsed_purge.md, line 54](../findings/t377_pulsed_purge.md?plain=1#L54), [records/LAB_RECORD.md, line 492](../records/LAB_RECORD.md?plain=1#L492), [records/LAB_RECORD.md, line 1230](../records/LAB_RECORD.md?plain=1#L1230)
[^2]: [records/LAB_RECORD.md, line 7](../records/LAB_RECORD.md?plain=1#L7), [report/audit/evidence_for_release.md, line 116](audit/evidence_for_release.md?plain=1#L116)
[^3]: [report/audit/evidence_for_release.md, line 116](audit/evidence_for_release.md?plain=1#L116)
[^4]: [report/killers.md, lines 7–11](killers.md?plain=1#L7-L11), [report/dossiers/13_frc_static_and_shell.md, lines 78–79](dossiers/13_frc_static_and_shell.md?plain=1#L78-L79)
[^5]: [report/dossiers/11_passive_mirrors_and_dense_lines.md, line 50](dossiers/11_passive_mirrors_and_dense_lines.md?plain=1#L50), [report/dossiers/15_frc_necklace.md, lines 52–53](dossiers/15_frc_necklace.md?plain=1#L52-L53)
[^6]: [report/dossiers/36_landscape.md, lines 363–377](dossiers/36_landscape.md?plain=1#L363-L377)
[^7]: [findings/t376_helium_debt_checks.md, line 3](../findings/t376_helium_debt_checks.md?plain=1#L3)
[^8]: [records/LAB_RECORD.md, line 962](../records/LAB_RECORD.md?plain=1#L962), [findings/t350_plant_ledger.md, line 225](../findings/t350_plant_ledger.md?plain=1#L225)
[^9]: [findings/t322_charge.md, line 38](../findings/t322_charge.md?plain=1#L38), [findings/t322_charge.md, line 39](../findings/t322_charge.md?plain=1#L39)
[^10]: [findings/t300_veto_check.md, line 7](../findings/t300_veto_check.md?plain=1#L7)
[^11]: [records/LAB_RECORD.md, line 461](../records/LAB_RECORD.md?plain=1#L461)
[^12]: [findings/t355_council18_screens.md, line 36](../findings/t355_council18_screens.md?plain=1#L36), [findings/t355_council18_screens.md, line 117](../findings/t355_council18_screens.md?plain=1#L117)
[^13]: [findings/t383_bend_alpha_checks.md, lines 95–106](../findings/t383_bend_alpha_checks.md?plain=1#L95-L106)
[^14]: [records/LAB_RECORD.md, line 494](../records/LAB_RECORD.md?plain=1#L494), [records/LAB_RECORD.md, line 496](../records/LAB_RECORD.md?plain=1#L496)
[^15]: [findings/t309_resonance.md, line 6](../findings/t309_resonance.md?plain=1#L6), [findings/t314_return_transport.md, line 7](../findings/t314_return_transport.md?plain=1#L7)
[^16]: [findings/t344_ash_sieve.md, line 74](../findings/t344_ash_sieve.md?plain=1#L74), [findings/t344_ash_sieve.md, line 80](../findings/t344_ash_sieve.md?plain=1#L80), [findings/t344_ash_sieve.md, line 85](../findings/t344_ash_sieve.md?plain=1#L85)
[^17]: [findings/t346_rf_anchor.md, line 3](../findings/t346_rf_anchor.md?plain=1#L3), [records/LAB_RECORD.md, line 1225](../records/LAB_RECORD.md?plain=1#L1225)
[^18]: [findings/t388_pulse_pinch_dipole.md, lines 65–72](../findings/t388_pulse_pinch_dipole.md?plain=1#L65-L72)
[^19]: [findings/t237_hill_stability.md, line 9](../findings/t237_hill_stability.md?plain=1#L9), [findings/t237_hill_stability.md, line 17](../findings/t237_hill_stability.md?plain=1#L17), [findings/t237_hill_stability.md, line 9](../findings/t237_hill_stability.md?plain=1#L9), [findings/t237_hill_stability.md, line 14](../findings/t237_hill_stability.md?plain=1#L14)
[^20]: [findings/bubble_confinement_law.md, line 38](../findings/bubble_confinement_law.md?plain=1#L38)
[^21]: [findings/t333_spin_supply.md, line 12](../findings/t333_spin_supply.md?plain=1#L12)
[^22]: [findings/t331_hill_spin.md, line 67](../findings/t331_hill_spin.md?plain=1#L67), [findings/t331_hill_spin.md, line 70](../findings/t331_hill_spin.md?plain=1#L70)
[^23]: [findings/t348_liner_cycle.md, line 24](../findings/t348_liner_cycle.md?plain=1#L24), [findings/t348_liner_cycle.md, line 102](../findings/t348_liner_cycle.md?plain=1#L102), [findings/t345_dense_line.md, line 10](../findings/t345_dense_line.md?plain=1#L10)
[^24]: [findings/t362_helium_debt.md, line 8](../findings/t362_helium_debt.md?plain=1#L8)
[^25]: [findings/t322_charge.md, line 38](../findings/t322_charge.md?plain=1#L38), [findings/t322_charge.md, line 39](../findings/t322_charge.md?plain=1#L39), [findings/t378_replay_audit.md, line 23](../findings/t378_replay_audit.md?plain=1#L23)
[^26]: [records/LAB_RECORD.md, line 1218](../records/LAB_RECORD.md?plain=1#L1218)
[^27]: [findings/t382_pocket_fill_recheck.md, line 9](../findings/t382_pocket_fill_recheck.md?plain=1#L9), [findings/t392_pocket_grid.md, line 3](../findings/t392_pocket_grid.md?plain=1#L3), [findings/t392_pocket_grid.md, line 12](../findings/t392_pocket_grid.md?plain=1#L12)
[^28]: [findings/t300_veto_check.md, line 7](../findings/t300_veto_check.md?plain=1#L7), [findings/t363_council19_screens.md, line 197](../findings/t363_council19_screens.md?plain=1#L197)
[^29]: [records/LAB_RECORD.md, line 1220](../records/LAB_RECORD.md?plain=1#L1220)
[^30]: [findings/t383_bend_alpha_checks.md, lines 95–106](../findings/t383_bend_alpha_checks.md?plain=1#L95-L106), [findings/t378_replay_audit.md, line 22](../findings/t378_replay_audit.md?plain=1#L22)
[^31]: [records/LAB_RECORD.md, line 1219](../records/LAB_RECORD.md?plain=1#L1219)
[^32]: [findings/t399_capped_trace.md, line 5](../findings/t399_capped_trace.md?plain=1#L5), [findings/t399_capped_trace.md, line 9](../findings/t399_capped_trace.md?plain=1#L9), [findings/t399_capped_trace.md, line 90](../findings/t399_capped_trace.md?plain=1#L90)
[^33]: [records/LAB_RECORD.md, line 1250](../records/LAB_RECORD.md?plain=1#L1250), [notes/t390_t392_reopening_tests.md, line 139](../notes/t390_t392_reopening_tests.md?plain=1#L139)
[^34]: [records/LAB_RECORD.md, line 427](../records/LAB_RECORD.md?plain=1#L427), [records/LAB_RECORD.md, line 1221](../records/LAB_RECORD.md?plain=1#L1221), [findings/t314_return_transport.md, line 7](../findings/t314_return_transport.md?plain=1#L7)
[^35]: [findings/t344_ash_sieve.md, line 74](../findings/t344_ash_sieve.md?plain=1#L74), [findings/t344_ash_sieve.md, line 80](../findings/t344_ash_sieve.md?plain=1#L80), [findings/t344_ash_sieve.md, line 85](../findings/t344_ash_sieve.md?plain=1#L85), [findings/t378_replay_audit.md, line 28](../findings/t378_replay_audit.md?plain=1#L28)
[^36]: [findings/t344_ash_sieve.md, lines 5–15](../findings/t344_ash_sieve.md?plain=1#L5-L15), [findings/t344_ash_sieve.md, line 31](../findings/t344_ash_sieve.md?plain=1#L31)
[^37]: [findings/t346_rf_anchor.md, line 237](../findings/t346_rf_anchor.md?plain=1#L237)
[^38]: [findings/t335_long_ellipse.md, line 3](../findings/t335_long_ellipse.md?plain=1#L3), [findings/t335_long_ellipse.md, line 120](../findings/t335_long_ellipse.md?plain=1#L120), [records/LAB_RECORD.md, line 1231](../records/LAB_RECORD.md?plain=1#L1231)
[^39]: [records/LAB_RECORD.md, line 1223](../records/LAB_RECORD.md?plain=1#L1223)
[^40]: [findings/t331_hill_spin.md, line 67](../findings/t331_hill_spin.md?plain=1#L67), [findings/t331_hill_spin.md, line 70](../findings/t331_hill_spin.md?plain=1#L70), [findings/t378_replay_audit.md, line 21](../findings/t378_replay_audit.md?plain=1#L21)
[^41]: [findings/t338_d_spin_wobble.md, line 24](../findings/t338_d_spin_wobble.md?plain=1#L24)
[^42]: [findings/t348_liner_cycle.md, line 24](../findings/t348_liner_cycle.md?plain=1#L24), [findings/t348_liner_cycle.md, line 102](../findings/t348_liner_cycle.md?plain=1#L102)
[^43]: [findings/t377_pulsed_purge.md, lines 15–16](../findings/t377_pulsed_purge.md?plain=1#L15-L16), [findings/t377_pulsed_purge.md, line 73](../findings/t377_pulsed_purge.md?plain=1#L73), [findings/t377_pulsed_purge.md, line 83](../findings/t377_pulsed_purge.md?plain=1#L83)
[^44]: [report/audit/evidence_for_release.md, line 116](audit/evidence_for_release.md?plain=1#L116), [report/audit/evidence_for_release.md, line 103](audit/evidence_for_release.md?plain=1#L103)
[^45]: [findings/t350_plant_ledger.md, line 29](../findings/t350_plant_ledger.md?plain=1#L29), [report/audit/evidence_for_release.md, line 118](audit/evidence_for_release.md?plain=1#L118)
[^46]: [report/audit/evidence_for_release.md, line 98](audit/evidence_for_release.md?plain=1#L98), [findings/t350_plant_ledger.md, line 36](../findings/t350_plant_ledger.md?plain=1#L36), [findings/t350_plant_ledger.md, line 43](../findings/t350_plant_ledger.md?plain=1#L43)
[^47]: [findings/t350_plant_ledger.md, line 247](../findings/t350_plant_ledger.md?plain=1#L247)
[^48]: [findings/t350_plant_ledger.md, line 38](../findings/t350_plant_ledger.md?plain=1#L38)
[^49]: [report/audit/evidence_for_release.md, line 118](audit/evidence_for_release.md?plain=1#L118), [findings/t350_plant_ledger.md, line 93](../findings/t350_plant_ledger.md?plain=1#L93)
[^50]: [report/audit/evidence_for_release.md, line 118](audit/evidence_for_release.md?plain=1#L118), [findings/t350_plant_ledger.md, line 95](../findings/t350_plant_ledger.md?plain=1#L95)
[^51]: [report/audit/evidence_for_release.md, line 118](audit/evidence_for_release.md?plain=1#L118), [findings/t350_plant_ledger.md, line 96](../findings/t350_plant_ledger.md?plain=1#L96)
[^52]: [report/audit/evidence_for_release.md, line 99](audit/evidence_for_release.md?plain=1#L99)
[^53]: [findings/t355_council18_screens.md, line 65](../findings/t355_council18_screens.md?plain=1#L65), [report/audit/evidence_for_release.md, line 117](audit/evidence_for_release.md?plain=1#L117)
[^54]: [findings/t350_plant_ledger.md, line 106](../findings/t350_plant_ledger.md?plain=1#L106), [scripts/t350_plant_ledger.py, line 158](../scripts/t350_plant_ledger.py?plain=1#L158), [scripts/t350_plant_ledger.py, line 159](../scripts/t350_plant_ledger.py?plain=1#L159)
[^55]: [scripts/t350_plant_ledger.py, line 146](../scripts/t350_plant_ledger.py?plain=1#L146), [scripts/t350_plant_ledger.py, line 165](../scripts/t350_plant_ledger.py?plain=1#L165), [findings/t363_council19_screens.md, line 75](../findings/t363_council19_screens.md?plain=1#L75)
[^56]: [report/audit/evidence_for_release.md, line 119](audit/evidence_for_release.md?plain=1#L119)
[^57]: [findings/t362_helium_debt.md, line 88](../findings/t362_helium_debt.md?plain=1#L88)
[^58]: [findings/t363_council19_screens.md, line 58](../findings/t363_council19_screens.md?plain=1#L58), [findings/t363_council19_screens.md, line 59](../findings/t363_council19_screens.md?plain=1#L59), [findings/t363_council19_screens.md, line 60](../findings/t363_council19_screens.md?plain=1#L60), [scripts/t350_plant_ledger.py, line 146](../scripts/t350_plant_ledger.py?plain=1#L146)
[^59]: [findings/t350_plant_ledger.md, line 106](../findings/t350_plant_ledger.md?plain=1#L106), [findings/t350_plant_ledger.md, line 251](../findings/t350_plant_ledger.md?plain=1#L251)
[^60]: [findings/t350_plant_ledger.md, line 110](../findings/t350_plant_ledger.md?plain=1#L110), [findings/t376_helium_debt_checks.md, line 46](../findings/t376_helium_debt_checks.md?plain=1#L46), [scripts/t350_plant_ledger.py, line 627](../scripts/t350_plant_ledger.py?plain=1#L627)
[^61]: [findings/t350_plant_ledger.md, line 111](../findings/t350_plant_ledger.md?plain=1#L111), [findings/t376_helium_debt_checks.md, line 46](../findings/t376_helium_debt_checks.md?plain=1#L46), [scripts/t350_plant_ledger.py, line 631](../scripts/t350_plant_ledger.py?plain=1#L631)
[^62]: [findings/t350_plant_ledger.md, line 112](../findings/t350_plant_ledger.md?plain=1#L112)
[^63]: [findings/t350_plant_ledger.md, line 113](../findings/t350_plant_ledger.md?plain=1#L113), [findings/t350_plant_ledger.md, line 118](../findings/t350_plant_ledger.md?plain=1#L118), [scripts/t350_plant_ledger.py, line 640](../scripts/t350_plant_ledger.py?plain=1#L640)
[^64]: [findings/t350_plant_ledger.md, line 110](../findings/t350_plant_ledger.md?plain=1#L110), [findings/t376_helium_debt_checks.md, line 46](../findings/t376_helium_debt_checks.md?plain=1#L46), [scripts/t350_plant_ledger.py, line 627](../scripts/t350_plant_ledger.py?plain=1#L627), [findings/t350_plant_ledger.md, line 111](../findings/t350_plant_ledger.md?plain=1#L111), [findings/t376_helium_debt_checks.md, line 46](../findings/t376_helium_debt_checks.md?plain=1#L46), [scripts/t350_plant_ledger.py, line 631](../scripts/t350_plant_ledger.py?plain=1#L631)
[^65]: [findings/t350_plant_ledger.md, line 106](../findings/t350_plant_ledger.md?plain=1#L106)
[^66]: [records/LAB_RECORD.md, line 1227](../records/LAB_RECORD.md?plain=1#L1227)
[^67]: [findings/t350_plant_ledger.md, line 3](../findings/t350_plant_ledger.md?plain=1#L3)
[^68]: [findings/t362_helium_debt.md, line 7](../findings/t362_helium_debt.md?plain=1#L7)
[^69]: [findings/t251_short_mirror.md, line 17](../findings/t251_short_mirror.md?plain=1#L17)
[^70]: [records/LAB_RECORD.md, line 1026](../records/LAB_RECORD.md?plain=1#L1026)
[^71]: [findings/t251_short_mirror.md, line 5](../findings/t251_short_mirror.md?plain=1#L5)
[^72]: [findings/direction_d_screens.md, line 118](../findings/direction_d_screens.md?plain=1#L118), [findings/direction_d_screens.md, line 126](../findings/direction_d_screens.md?plain=1#L126)
[^73]: [findings/t277_split.md, line 7](../findings/t277_split.md?plain=1#L7), [findings/t277_split.md, line 9](../findings/t277_split.md?plain=1#L9), [findings/t277_split.md, line 10](../findings/t277_split.md?plain=1#L10)
[^74]: [findings/t277_split.md, line 14](../findings/t277_split.md?plain=1#L14)
[^75]: [findings/t277_split.md, line 64](../findings/t277_split.md?plain=1#L64), [findings/t277_split.md, line 65](../findings/t277_split.md?plain=1#L65)
[^76]: [findings/t277_split.md, line 30](../findings/t277_split.md?plain=1#L30), [findings/t277_split.md, line 31](../findings/t277_split.md?plain=1#L31)
[^77]: [findings/t279_paths.md, line 3](../findings/t279_paths.md?plain=1#L3)
[^78]: [findings/t277_split.md, line 66](../findings/t277_split.md?plain=1#L66)
[^79]: [notes/publication/supersession_audit.md, lines 31–42](../notes/publication/supersession_audit.md?plain=1#L31-L42), [report/audit/evidence_for_release.md, line 102](audit/evidence_for_release.md?plain=1#L102), [findings/direction_d_screens.md, line 62](../findings/direction_d_screens.md?plain=1#L62), [report/audit/evidence_for_release.md, line 100](audit/evidence_for_release.md?plain=1#L100)
[^80]: [findings/direction_d_screens.md, line 132](../findings/direction_d_screens.md?plain=1#L132), [findings/t277_split.md, line 38](../findings/t277_split.md?plain=1#L38), [findings/t277_split.md, line 40](../findings/t277_split.md?plain=1#L40), [findings/t277_split.md, line 44](../findings/t277_split.md?plain=1#L44), [findings/t277_split.md, line 45](../findings/t277_split.md?plain=1#L45)
[^81]: [findings/t282_pump.md, line 8](../findings/t282_pump.md?plain=1#L8), [findings/t282_pump.md, line 12](../findings/t282_pump.md?plain=1#L12), [findings/t282_pump.md, line 16](../findings/t282_pump.md?plain=1#L16)
[^82]: [findings/t282_pump.md, line 3](../findings/t282_pump.md?plain=1#L3)
[^83]: [findings/t350_plant_ledger.md, line 225](../findings/t350_plant_ledger.md?plain=1#L225), [records/LAB_RECORD.md, line 461](../records/LAB_RECORD.md?plain=1#L461)
[^84]: [findings/t362_helium_debt.md, line 20](../findings/t362_helium_debt.md?plain=1#L20)
[^85]: [findings/t362_helium_debt.md, line 128](../findings/t362_helium_debt.md?plain=1#L128)
[^86]: [findings/stage3a_s6a_alpha_channel.md, line 502](../findings/stage3a_s6a_alpha_channel.md?plain=1#L502), [findings/stage3a_s6a_alpha_channel.md, line 612](../findings/stage3a_s6a_alpha_channel.md?plain=1#L612)
[^87]: [findings/stage3a_s6a_alpha_channel.md, line 502](../findings/stage3a_s6a_alpha_channel.md?plain=1#L502), [records/LAB_RECORD.md, line 1183](../records/LAB_RECORD.md?plain=1#L1183)
[^88]: [records/LAB_RECORD.md, line 227](../records/LAB_RECORD.md?plain=1#L227)
[^89]: [records/LAB_RECORD.md, line 235](../records/LAB_RECORD.md?plain=1#L235)
[^90]: [records/LAB_RECORD.md, line 236](../records/LAB_RECORD.md?plain=1#L236)
[^91]: [records/LAB_RECORD.md, line 236](../records/LAB_RECORD.md?plain=1#L236), [records/LAB_RECORD.md, line 1193](../records/LAB_RECORD.md?plain=1#L1193)
[^92]: [records/LAB_RECORD.md, lines 1192–1193](../records/LAB_RECORD.md?plain=1#L1192-L1193)
[^93]: [findings/t362_helium_debt.md, line 23](../findings/t362_helium_debt.md?plain=1#L23), [findings/t362_helium_debt.md, line 115](../findings/t362_helium_debt.md?plain=1#L115)
[^94]: [findings/t362_helium_debt.md, line 22](../findings/t362_helium_debt.md?plain=1#L22), [findings/t362_helium_debt.md, line 23](../findings/t362_helium_debt.md?plain=1#L23), [findings/t362_helium_debt.md, line 3](../findings/t362_helium_debt.md?plain=1#L3)
[^95]: [findings/t362_helium_debt.md, line 22](../findings/t362_helium_debt.md?plain=1#L22)
[^96]: [findings/t362_helium_debt.md, line 33](../findings/t362_helium_debt.md?plain=1#L33)
[^97]: [findings/t362_helium_debt.md, line 34](../findings/t362_helium_debt.md?plain=1#L34)
[^98]: [findings/t362_helium_debt.md, line 35](../findings/t362_helium_debt.md?plain=1#L35)
[^99]: [findings/t362_helium_debt.md, line 117](../findings/t362_helium_debt.md?plain=1#L117)
[^100]: [findings/t362_helium_debt.md, line 118](../findings/t362_helium_debt.md?plain=1#L118)
[^101]: [findings/t362_helium_debt.md, line 119](../findings/t362_helium_debt.md?plain=1#L119)
[^102]: [findings/t362_helium_debt.md, line 117](../findings/t362_helium_debt.md?plain=1#L117), [findings/t362_helium_debt.md, line 118](../findings/t362_helium_debt.md?plain=1#L118), [findings/t362_helium_debt.md, line 119](../findings/t362_helium_debt.md?plain=1#L119)
[^103]: [findings/t362_helium_debt.md, line 109](../findings/t362_helium_debt.md?plain=1#L109)
[^104]: [report/audit/evidence_for_release.md, line 120](audit/evidence_for_release.md?plain=1#L120)
[^105]: [records/LAB_RECORD.md, line 1002](../records/LAB_RECORD.md?plain=1#L1002)
[^106]: [records/LAB_RECORD.md, line 1230](../records/LAB_RECORD.md?plain=1#L1230)
[^107]: [findings/t362_helium_debt.md, line 51](../findings/t362_helium_debt.md?plain=1#L51), [findings/t362_helium_debt.md, line 52](../findings/t362_helium_debt.md?plain=1#L52)
[^108]: [findings/t376_helium_debt_checks.md, line 9](../findings/t376_helium_debt_checks.md?plain=1#L9), [findings/t376_helium_debt_checks.md, line 18](../findings/t376_helium_debt_checks.md?plain=1#L18), [findings/t376_helium_debt_checks.md, line 19](../findings/t376_helium_debt_checks.md?plain=1#L19), [findings/t376_helium_debt_checks.md, line 27](../findings/t376_helium_debt_checks.md?plain=1#L27)
[^109]: [findings/t376_helium_debt_checks.md, lines 11–12](../findings/t376_helium_debt_checks.md?plain=1#L11-L12), [findings/t376_helium_debt_checks.md, lines 32–34](../findings/t376_helium_debt_checks.md?plain=1#L32-L34), [findings/t376_helium_debt_checks.md, line 38](../findings/t376_helium_debt_checks.md?plain=1#L38)
[^110]: [findings/t376_helium_debt_checks.md, line 14](../findings/t376_helium_debt_checks.md?plain=1#L14)
[^111]: [findings/t376_helium_debt_checks.md, line 39](../findings/t376_helium_debt_checks.md?plain=1#L39), [findings/t376_helium_debt_checks.md, line 40](../findings/t376_helium_debt_checks.md?plain=1#L40)
[^112]: [findings/t376_helium_debt_checks.md, line 44](../findings/t376_helium_debt_checks.md?plain=1#L44)
[^113]: [findings/t376_helium_debt_checks.md, line 44](../findings/t376_helium_debt_checks.md?plain=1#L44), [findings/t376_helium_debt_checks.md, line 48](../findings/t376_helium_debt_checks.md?plain=1#L48)
[^114]: [findings/t376_helium_debt_checks.md, line 49](../findings/t376_helium_debt_checks.md?plain=1#L49), [findings/t376_helium_debt_checks.md, line 51](../findings/t376_helium_debt_checks.md?plain=1#L51)
[^115]: [findings/t362_helium_debt.md, line 70](../findings/t362_helium_debt.md?plain=1#L70)
[^116]: [findings/t362_helium_debt.md, line 73](../findings/t362_helium_debt.md?plain=1#L73), [records/LAB_RECORD.md, line 473](../records/LAB_RECORD.md?plain=1#L473)
[^117]: [findings/t362_helium_debt.md, line 65](../findings/t362_helium_debt.md?plain=1#L65)
[^118]: [findings/t376_helium_debt_checks.md, line 36](../findings/t376_helium_debt_checks.md?plain=1#L36), [findings/t362_helium_debt.md, line 8](../findings/t362_helium_debt.md?plain=1#L8)
[^119]: [report/audit/evidence_for_release.md, line 105](audit/evidence_for_release.md?plain=1#L105), [findings/t362_helium_debt.md, line 3](../findings/t362_helium_debt.md?plain=1#L3)
[^120]: [report/audit/evidence_for_release.md, line 105](audit/evidence_for_release.md?plain=1#L105)
[^121]: [report/audit/evidence_for_release.md, line 106](audit/evidence_for_release.md?plain=1#L106)
[^122]: [scripts/t350_plant_ledger.py, line 146](../scripts/t350_plant_ledger.py?plain=1#L146), [findings/t363_council19_screens.md, line 75](../findings/t363_council19_screens.md?plain=1#L75)
[^123]: [report/audit/evidence_for_release.md, line 107](audit/evidence_for_release.md?plain=1#L107), [records/LAB_RECORD.md, line 1026](../records/LAB_RECORD.md?plain=1#L1026)
[^124]: [report/audit/evidence_for_release.md, line 104](audit/evidence_for_release.md?plain=1#L104), [report/audit/evidence_for_release.md, line 243](audit/evidence_for_release.md?plain=1#L243)
[^125]: [findings/t350_plant_ledger.md, line 225](../findings/t350_plant_ledger.md?plain=1#L225)
[^126]: [findings/t350_plant_ledger.md, line 219](../findings/t350_plant_ledger.md?plain=1#L219), [findings/t350_plant_ledger.md, line 223](../findings/t350_plant_ledger.md?plain=1#L223)
[^127]: [findings/t350_plant_ledger.md, line 208](../findings/t350_plant_ledger.md?plain=1#L208), [findings/t350_plant_ledger.md, line 206](../findings/t350_plant_ledger.md?plain=1#L206), [findings/t350_plant_ledger.md, line 215](../findings/t350_plant_ledger.md?plain=1#L215)
[^128]: [records/LAB_RECORD.md, line 962](../records/LAB_RECORD.md?plain=1#L962), [findings/t350_plant_ledger.md, line 227](../findings/t350_plant_ledger.md?plain=1#L227)
[^129]: [findings/t360_plain_tandem_alpha_exit.md, line 3](../findings/t360_plain_tandem_alpha_exit.md?plain=1#L3), [findings/t360_plain_tandem_alpha_exit.md, line 37](../findings/t360_plain_tandem_alpha_exit.md?plain=1#L37), [records/LAB_RECORD.md, line 471](../records/LAB_RECORD.md?plain=1#L471)
[^130]: [findings/t360_plain_tandem_alpha_exit.md, line 7](../findings/t360_plain_tandem_alpha_exit.md?plain=1#L7)
[^131]: [findings/t360_plain_tandem_alpha_exit.md, line 3](../findings/t360_plain_tandem_alpha_exit.md?plain=1#L3)
[^132]: [findings/t360_plain_tandem_alpha_exit.md, line 104](../findings/t360_plain_tandem_alpha_exit.md?plain=1#L104), [findings/t360_plain_tandem_alpha_exit.md, line 5](../findings/t360_plain_tandem_alpha_exit.md?plain=1#L5)
[^133]: [records/LAB_RECORD.md, line 1226](../records/LAB_RECORD.md?plain=1#L1226), [records/LAB_RECORD.md, line 472](../records/LAB_RECORD.md?plain=1#L472)
[^134]: [findings/t364_exit_pocket_gate.md, line 12](../findings/t364_exit_pocket_gate.md?plain=1#L12), [findings/t364_exit_pocket_gate.md, line 14](../findings/t364_exit_pocket_gate.md?plain=1#L14)
[^135]: [findings/t364_exit_pocket_gate.md, lines 42–52](../findings/t364_exit_pocket_gate.md?plain=1#L42-L52), [findings/t387_review5_checks.md, lines 9–11](../findings/t387_review5_checks.md?plain=1#L9-L11)
[^136]: [findings/t387_review5_checks.md, line 7](../findings/t387_review5_checks.md?plain=1#L7), [findings/t387_review5_checks.md, lines 9–11](../findings/t387_review5_checks.md?plain=1#L9-L11), [findings/t387_review5_checks.md, line 23](../findings/t387_review5_checks.md?plain=1#L23), [findings/t387_review5_checks.md, lines 34–40](../findings/t387_review5_checks.md?plain=1#L34-L40)
[^137]: [findings/t387_review5_checks.md, line 7](../findings/t387_review5_checks.md?plain=1#L7), [findings/t387_review5_checks.md, line 23](../findings/t387_review5_checks.md?plain=1#L23), [findings/t387_review5_checks.md, lines 34–40](../findings/t387_review5_checks.md?plain=1#L34-L40), [records/LAB_RECORD.md, line 475](../records/LAB_RECORD.md?plain=1#L475)
[^138]: [findings/t355_council18_screens.md, line 36](../findings/t355_council18_screens.md?plain=1#L36), [findings/t355_council18_screens.md, line 116](../findings/t355_council18_screens.md?plain=1#L116), [findings/t355_council18_screens.md, line 117](../findings/t355_council18_screens.md?plain=1#L117), [findings/t355_council18_screens.md, line 125](../findings/t355_council18_screens.md?plain=1#L125)
[^139]: [findings/t364_exit_pocket_gate.md, lines 174–175](../findings/t364_exit_pocket_gate.md?plain=1#L174-L175), [findings/t364_exit_pocket_gate.md, line 178](../findings/t364_exit_pocket_gate.md?plain=1#L178)
[^140]: [findings/t364_exit_pocket_gate.md, lines 179–184](../findings/t364_exit_pocket_gate.md?plain=1#L179-L184), [findings/t364_exit_pocket_gate.md, line 201](../findings/t364_exit_pocket_gate.md?plain=1#L201)
[^141]: [records/LAB_RECORD.md, line 1226](../records/LAB_RECORD.md?plain=1#L1226)
[^142]: [findings/t344_ash_sieve.md, line 8](../findings/t344_ash_sieve.md?plain=1#L8), [findings/t344_ash_sieve.md, line 10](../findings/t344_ash_sieve.md?plain=1#L10)
[^143]: [findings/t378_replay_audit.md, line 28](../findings/t378_replay_audit.md?plain=1#L28)
[^144]: [findings/t344_ash_sieve.md, line 13](../findings/t344_ash_sieve.md?plain=1#L13), [findings/t344_ash_sieve.md, line 31](../findings/t344_ash_sieve.md?plain=1#L31)
[^145]: [records/LAB_RECORD.md, line 1225](../records/LAB_RECORD.md?plain=1#L1225)
[^146]: [records/LAB_RECORD.md, line 1027](../records/LAB_RECORD.md?plain=1#L1027), [report/audit/evidence_for_release.md, line 109](audit/evidence_for_release.md?plain=1#L109)
[^147]: [records/LAB_RECORD.md, line 1027](../records/LAB_RECORD.md?plain=1#L1027), [records/LAB_RECORD.md, line 1230](../records/LAB_RECORD.md?plain=1#L1230)
[^148]: [records/LAB_RECORD.md, line 1031](../records/LAB_RECORD.md?plain=1#L1031)
[^149]: [records/LAB_RECORD.md, line 1250](../records/LAB_RECORD.md?plain=1#L1250)
[^150]: [records/LAB_RECORD.md, line 1032](../records/LAB_RECORD.md?plain=1#L1032), [records/LAB_RECORD.md, lines 1230–1231](../records/LAB_RECORD.md?plain=1#L1230-L1231), [findings/t344_ash_sieve.md, line 13](../findings/t344_ash_sieve.md?plain=1#L13), [findings/t344_ash_sieve.md, line 31](../findings/t344_ash_sieve.md?plain=1#L31)
[^151]: [records/LAB_RECORD.md, line 488](../records/LAB_RECORD.md?plain=1#L488), [scripts/t377_pulsed_purge.py, line 67](../scripts/t377_pulsed_purge.py?plain=1#L67), [scripts/t377_pulsed_purge.py, line 69](../scripts/t377_pulsed_purge.py?plain=1#L69), [findings/t377_pulsed_purge.json, line 5](../findings/t377_pulsed_purge.json?plain=1#L5), [findings/t377_pulsed_purge.json, line 20](../findings/t377_pulsed_purge.json?plain=1#L20)
[^152]: [findings/t377_pulsed_purge.md, lines 30–31](../findings/t377_pulsed_purge.md?plain=1#L30-L31), [findings/t377_pulsed_purge.md, line 29](../findings/t377_pulsed_purge.md?plain=1#L29), [findings/t377_pulsed_purge.md, line 32](../findings/t377_pulsed_purge.md?plain=1#L32), [findings/t377_pulsed_purge.md, line 36](../findings/t377_pulsed_purge.md?plain=1#L36)
[^153]: [findings/t377_pulsed_purge.md, line 33](../findings/t377_pulsed_purge.md?plain=1#L33)
[^154]: [findings/t377_pulsed_purge.md, line 37](../findings/t377_pulsed_purge.md?plain=1#L37), [findings/t377_pulsed_purge.md, line 38](../findings/t377_pulsed_purge.md?plain=1#L38), [scripts/t377_pulsed_purge.py, line 546](../scripts/t377_pulsed_purge.py?plain=1#L546)
[^155]: [findings/t377_pulsed_purge.md, line 51](../findings/t377_pulsed_purge.md?plain=1#L51), [findings/t377_pulsed_purge.md, line 48](../findings/t377_pulsed_purge.md?plain=1#L48), [findings/t377_pulsed_purge.json, line 86](../findings/t377_pulsed_purge.json?plain=1#L86), [findings/t377_pulsed_purge.json, line 902](../findings/t377_pulsed_purge.json?plain=1#L902), [findings/t377_pulsed_purge.json, line 905](../findings/t377_pulsed_purge.json?plain=1#L905), [findings/t377_pulsed_purge.json, line 619](../findings/t377_pulsed_purge.json?plain=1#L619), [scripts/t377_pulsed_purge.py, line 796](../scripts/t377_pulsed_purge.py?plain=1#L796)
[^156]: [findings/t377_pulsed_purge.md, line 38](../findings/t377_pulsed_purge.md?plain=1#L38), [findings/t377_pulsed_purge.md, line 44](../findings/t377_pulsed_purge.md?plain=1#L44)
[^157]: [findings/t381_purge_stock_check.md, lines 49–59](../findings/t381_purge_stock_check.md?plain=1#L49-L59), [records/LAB_RECORD.md, line 492](../records/LAB_RECORD.md?plain=1#L492)
[^158]: [records/LAB_RECORD.md, line 488](../records/LAB_RECORD.md?plain=1#L488), [findings/t377_pulsed_purge.md, line 44](../findings/t377_pulsed_purge.md?plain=1#L44), [findings/t377_pulsed_purge.md, line 37](../findings/t377_pulsed_purge.md?plain=1#L37), [findings/t377_pulsed_purge.json, line 87](../findings/t377_pulsed_purge.json?plain=1#L87), [scripts/t377_pulsed_purge.py, line 70](../scripts/t377_pulsed_purge.py?plain=1#L70)
[^159]: [findings/t377_pulsed_purge.md, line 52](../findings/t377_pulsed_purge.md?plain=1#L52), [findings/t377_pulsed_purge.md, line 53](../findings/t377_pulsed_purge.md?plain=1#L53), [findings/t377_pulsed_purge.json, line 1019](../findings/t377_pulsed_purge.json?plain=1#L1019), [findings/t377_pulsed_purge.json, line 1020](../findings/t377_pulsed_purge.json?plain=1#L1020)
[^160]: [findings/t377_pulsed_purge.md, line 65](../findings/t377_pulsed_purge.md?plain=1#L65)
[^161]: [scripts/t377_pulsed_purge.py, line 798](../scripts/t377_pulsed_purge.py?plain=1#L798), [scripts/t377_pulsed_purge.py, line 804](../scripts/t377_pulsed_purge.py?plain=1#L804)
[^162]: [findings/t377_pulsed_purge.json, line 987](../findings/t377_pulsed_purge.json?plain=1#L987), [findings/t377_pulsed_purge.json, line 999](../findings/t377_pulsed_purge.json?plain=1#L999)
[^163]: [findings/t377_pulsed_purge.md, line 53](../findings/t377_pulsed_purge.md?plain=1#L53), [findings/t377_pulsed_purge.md, line 62](../findings/t377_pulsed_purge.md?plain=1#L62), [findings/t377_pulsed_purge.json, line 992](../findings/t377_pulsed_purge.json?plain=1#L992), [findings/t377_pulsed_purge.json, line 997](../findings/t377_pulsed_purge.json?plain=1#L997)
[^164]: [scripts/t377_pulsed_purge.py, line 792](../scripts/t377_pulsed_purge.py?plain=1#L792), [scripts/t377_pulsed_purge.py, line 806](../scripts/t377_pulsed_purge.py?plain=1#L806), [findings/t377_pulsed_purge.json, line 1051](../findings/t377_pulsed_purge.json?plain=1#L1051)
[^165]: [scripts/t377_pulsed_purge.py, line 806](../scripts/t377_pulsed_purge.py?plain=1#L806), [scripts/t377_pulsed_purge.py, line 704](../scripts/t377_pulsed_purge.py?plain=1#L704), [findings/t377_pulsed_purge.md, line 58](../findings/t377_pulsed_purge.md?plain=1#L58)
[^166]: [scripts/t377_pulsed_purge.py, line 704](../scripts/t377_pulsed_purge.py?plain=1#L704), [scripts/t377_pulsed_purge.py, line 713](../scripts/t377_pulsed_purge.py?plain=1#L713), [scripts/t377_pulsed_purge.py, line 824](../scripts/t377_pulsed_purge.py?plain=1#L824)
[^167]: [findings/t377_pulsed_purge.md, line 52](../findings/t377_pulsed_purge.md?plain=1#L52)
[^168]: [findings/t377_pulsed_purge.md, line 53](../findings/t377_pulsed_purge.md?plain=1#L53)
[^169]: [findings/t377_pulsed_purge.md, line 54](../findings/t377_pulsed_purge.md?plain=1#L54)
[^170]: [findings/t377_pulsed_purge.md, line 62](../findings/t377_pulsed_purge.md?plain=1#L62), [findings/t377_pulsed_purge.md, line 63](../findings/t377_pulsed_purge.md?plain=1#L63)
[^171]: [findings/t377_pulsed_purge.md, line 54](../findings/t377_pulsed_purge.md?plain=1#L54), [findings/t377_pulsed_purge.json, line 1011](../findings/t377_pulsed_purge.json?plain=1#L1011), [findings/t377_pulsed_purge.json, line 1012](../findings/t377_pulsed_purge.json?plain=1#L1012), [findings/t377_pulsed_purge.json, line 1021](../findings/t377_pulsed_purge.json?plain=1#L1021)
[^172]: [findings/t377_pulsed_purge.json, line 1049](../findings/t377_pulsed_purge.json?plain=1#L1049), [findings/t377_pulsed_purge.json, line 1050](../findings/t377_pulsed_purge.json?plain=1#L1050)
[^173]: [findings/t381_purge_stock_check.md, lines 65–74](../findings/t381_purge_stock_check.md?plain=1#L65-L74)
[^174]: [findings/t377_pulsed_purge.md, line 85](../findings/t377_pulsed_purge.md?plain=1#L85), [findings/t377_pulsed_purge.md, line 54](../findings/t377_pulsed_purge.md?plain=1#L54)
[^175]: [findings/t377_pulsed_purge.md, line 3](../findings/t377_pulsed_purge.md?plain=1#L3)
[^176]: [findings/t377_pulsed_purge.md, line 77](../findings/t377_pulsed_purge.md?plain=1#L77), [findings/t377_pulsed_purge.md, line 83](../findings/t377_pulsed_purge.md?plain=1#L83), [findings/t377_pulsed_purge.json, line 554](../findings/t377_pulsed_purge.json?plain=1#L554), [findings/t377_pulsed_purge.json, line 741](../findings/t377_pulsed_purge.json?plain=1#L741), [scripts/t377_pulsed_purge.py, line 522](../scripts/t377_pulsed_purge.py?plain=1#L522), [scripts/t377_pulsed_purge.py, line 562](../scripts/t377_pulsed_purge.py?plain=1#L562)
[^177]: [findings/t377_pulsed_purge.md, line 15](../findings/t377_pulsed_purge.md?plain=1#L15), [findings/t381_purge_stock_check.md, lines 65–69](../findings/t381_purge_stock_check.md?plain=1#L65-L69)
[^178]: [findings/t377_pulsed_purge.md, line 67](../findings/t377_pulsed_purge.md?plain=1#L67), [findings/t377_pulsed_purge.md, line 71](../findings/t377_pulsed_purge.md?plain=1#L71)
[^179]: [scripts/t377_pulsed_purge.py, line 519](../scripts/t377_pulsed_purge.py?plain=1#L519), [scripts/t377_pulsed_purge.py, line 525](../scripts/t377_pulsed_purge.py?plain=1#L525)
[^180]: [findings/t377_pulsed_purge.md, line 34](../findings/t377_pulsed_purge.md?plain=1#L34), [findings/t377_pulsed_purge.md, line 39](../findings/t377_pulsed_purge.md?plain=1#L39)
[^181]: [findings/t377_pulsed_purge.md, line 40](../findings/t377_pulsed_purge.md?plain=1#L40)
[^182]: [findings/t377_pulsed_purge.md, line 73](../findings/t377_pulsed_purge.md?plain=1#L73), [findings/t377_pulsed_purge.md, line 83](../findings/t377_pulsed_purge.md?plain=1#L83)
[^183]: [scripts/t377_pulsed_purge.py, line 552](../scripts/t377_pulsed_purge.py?plain=1#L552), [scripts/t377_pulsed_purge.py, line 559](../scripts/t377_pulsed_purge.py?plain=1#L559), [scripts/t377_pulsed_purge.py, line 561](../scripts/t377_pulsed_purge.py?plain=1#L561), [scripts/t377_pulsed_purge.py, line 564](../scripts/t377_pulsed_purge.py?plain=1#L564), [scripts/t377_pulsed_purge.py, line 567](../scripts/t377_pulsed_purge.py?plain=1#L567), [scripts/t377_pulsed_purge.py, line 568](../scripts/t377_pulsed_purge.py?plain=1#L568)
[^184]: [findings/t377_pulsed_purge.md, line 80](../findings/t377_pulsed_purge.md?plain=1#L80), [findings/t377_pulsed_purge.md, line 83](../findings/t377_pulsed_purge.md?plain=1#L83), [findings/t377_pulsed_purge.json, line 559](../findings/t377_pulsed_purge.json?plain=1#L559), [findings/t377_pulsed_purge.json, line 746](../findings/t377_pulsed_purge.json?plain=1#L746), [scripts/t377_pulsed_purge.py, line 592](../scripts/t377_pulsed_purge.py?plain=1#L592)
[^185]: [scripts/t377_pulsed_purge.py, line 540](../scripts/t377_pulsed_purge.py?plain=1#L540), [scripts/t377_pulsed_purge.py, line 555](../scripts/t377_pulsed_purge.py?plain=1#L555), [scripts/t377_pulsed_purge.py, line 585](../scripts/t377_pulsed_purge.py?plain=1#L585), [findings/t377_pulsed_purge.md, line 67](../findings/t377_pulsed_purge.md?plain=1#L67), [findings/t377_pulsed_purge.md, line 73](../findings/t377_pulsed_purge.md?plain=1#L73)
[^186]: [records/LAB_RECORD.md, line 492](../records/LAB_RECORD.md?plain=1#L492), [findings/t381_purge_stock_check.md, line 9](../findings/t381_purge_stock_check.md?plain=1#L9), [findings/t381_purge_stock_check.md, line 19](../findings/t381_purge_stock_check.md?plain=1#L19), [findings/t381_purge_stock_check.md, line 45](../findings/t381_purge_stock_check.md?plain=1#L45)
[^187]: [report/killers.md, line 202](killers.md?plain=1#L202), [report/killers.md, lines 212–222](killers.md?plain=1#L212-L222)
[^188]: [report/dossiers/01_plain_dt_tandem.md, line 57](dossiers/01_plain_dt_tandem.md?plain=1#L57), [findings/t377_pulsed_purge.md, line 3](../findings/t377_pulsed_purge.md?plain=1#L3)
[^189]: [report/killers.md, lines 217–218](killers.md?plain=1#L217-L218), [findings/t381_purge_stock_check.md, line 37](../findings/t381_purge_stock_check.md?plain=1#L37)
[^190]: [findings/t377_pulsed_purge.md, lines 67–73](../findings/t377_pulsed_purge.md?plain=1#L67-L73), [report/dossiers/04_helium_exits.md, line 114](dossiers/04_helium_exits.md?plain=1#L114), [report/killers.md, line 230](killers.md?plain=1#L230)
[^191]: [findings/t377_pulsed_purge.md, line 54](../findings/t377_pulsed_purge.md?plain=1#L54), [scripts/t377_pulsed_purge.py, line 547](../scripts/t377_pulsed_purge.py?plain=1#L547), [scripts/t377_pulsed_purge.py, line 551](../scripts/t377_pulsed_purge.py?plain=1#L551), [scripts/t377_pulsed_purge.py, line 554](../scripts/t377_pulsed_purge.py?plain=1#L554), [scripts/t377_pulsed_purge.py, line 571](../scripts/t377_pulsed_purge.py?plain=1#L571), [scripts/t377_pulsed_purge.py, line 582](../scripts/t377_pulsed_purge.py?plain=1#L582), [scripts/t377_pulsed_purge.py, line 586](../scripts/t377_pulsed_purge.py?plain=1#L586), [scripts/t377_pulsed_purge.py, line 587](../scripts/t377_pulsed_purge.py?plain=1#L587)
[^192]: [findings/t377_pulsed_purge.md, line 7](../findings/t377_pulsed_purge.md?plain=1#L7)
[^193]: [report/audit/evidence_for_release.md, line 123](audit/evidence_for_release.md?plain=1#L123), [findings/t322_charge.md, line 9](../findings/t322_charge.md?plain=1#L9), [findings/t322_charge.md, line 11](../findings/t322_charge.md?plain=1#L11), [findings/t322_charge.md, line 21](../findings/t322_charge.md?plain=1#L21), [findings/t322_charge.md, line 29](../findings/t322_charge.md?plain=1#L29)
[^194]: [findings/t322_charge.md, line 35](../findings/t322_charge.md?plain=1#L35), [findings/t322_charge.md, line 36](../findings/t322_charge.md?plain=1#L36), [findings/t322_charge.md, line 38](../findings/t322_charge.md?plain=1#L38), [findings/t322_charge.md, line 39](../findings/t322_charge.md?plain=1#L39)
[^195]: [findings/t378_replay_audit.md, line 23](../findings/t378_replay_audit.md?plain=1#L23)
[^196]: [findings/t322_charge.md, line 9](../findings/t322_charge.md?plain=1#L9)
[^197]: [findings/t322_charge.md, line 9](../findings/t322_charge.md?plain=1#L9), [findings/t322_charge.md, line 15](../findings/t322_charge.md?plain=1#L15)
[^198]: [findings/t322_charge.md, line 29](../findings/t322_charge.md?plain=1#L29)
[^199]: [findings/t322_charge.md, line 19](../findings/t322_charge.md?plain=1#L19), [findings/t322_charge.md, line 21](../findings/t322_charge.md?plain=1#L21), [findings/t322_charge.md, line 27](../findings/t322_charge.md?plain=1#L27)
[^200]: [findings/t325_charge_fit.md, line 3](../findings/t325_charge_fit.md?plain=1#L3), [findings/t325_charge_fit.md, line 8](../findings/t325_charge_fit.md?plain=1#L8), [findings/t325_charge_fit.md, line 14](../findings/t325_charge_fit.md?plain=1#L14)
[^201]: [findings/t354_split_plug.md, line 21](../findings/t354_split_plug.md?plain=1#L21), [findings/t354_split_plug.md, line 22](../findings/t354_split_plug.md?plain=1#L22), [findings/t354_split_plug.md, line 24](../findings/t354_split_plug.md?plain=1#L24), [findings/t354_split_plug.md, line 25](../findings/t354_split_plug.md?plain=1#L25), [findings/t354_split_plug.md, line 26](../findings/t354_split_plug.md?plain=1#L26)
[^202]: [findings/t382_pocket_fill_recheck.md, line 72](../findings/t382_pocket_fill_recheck.md?plain=1#L72)
[^203]: [findings/t382_pocket_fill_recheck.md, line 3](../findings/t382_pocket_fill_recheck.md?plain=1#L3), [findings/t382_pocket_fill_recheck.md, line 53](../findings/t382_pocket_fill_recheck.md?plain=1#L53)
[^204]: [findings/t366_pocket_fill.md, lines 5–7](../findings/t366_pocket_fill.md?plain=1#L5-L7), [records/LAB_RECORD.md, line 493](../records/LAB_RECORD.md?plain=1#L493), [records/LAB_RECORD.md, line 1003](../records/LAB_RECORD.md?plain=1#L1003), [findings/t382_pocket_fill_recheck.md, line 9](../findings/t382_pocket_fill_recheck.md?plain=1#L9), [findings/t382_pocket_fill_recheck.md, lines 13–23](../findings/t382_pocket_fill_recheck.md?plain=1#L13-L23)
[^205]: [findings/t382_pocket_fill_recheck.md, line 3](../findings/t382_pocket_fill_recheck.md?plain=1#L3), [findings/t382_pocket_fill_recheck.md, line 9](../findings/t382_pocket_fill_recheck.md?plain=1#L9)
[^206]: [findings/t392_pocket_grid.md, line 3](../findings/t392_pocket_grid.md?plain=1#L3), [findings/t392_pocket_grid.md, lines 33–34](../findings/t392_pocket_grid.md?plain=1#L33-L34)
[^207]: [findings/t392_pocket_grid.md, line 110](../findings/t392_pocket_grid.md?plain=1#L110), [findings/t392_pocket_grid.md, line 134](../findings/t392_pocket_grid.md?plain=1#L134)
[^208]: [findings/t392_pocket_grid.md, line 3](../findings/t392_pocket_grid.md?plain=1#L3), [findings/t392_pocket_grid.md, line 12](../findings/t392_pocket_grid.md?plain=1#L12)
[^209]: [records/LAB_RECORD.md, line 493](../records/LAB_RECORD.md?plain=1#L493), [records/LAB_RECORD.md, line 1003](../records/LAB_RECORD.md?plain=1#L1003), [records/LAB_RECORD.md, line 1226](../records/LAB_RECORD.md?plain=1#L1226), [records/LAB_RECORD.md, line 1231](../records/LAB_RECORD.md?plain=1#L1231), [findings/t382_pocket_fill_recheck.md, line 3](../findings/t382_pocket_fill_recheck.md?plain=1#L3), [findings/t382_pocket_fill_recheck.md, line 9](../findings/t382_pocket_fill_recheck.md?plain=1#L9)
[^210]: [findings/t301_budget.md, line 12](../findings/t301_budget.md?plain=1#L12), [findings/t301_budget.md, line 14](../findings/t301_budget.md?plain=1#L14), [findings/t304_sloshing.md, line 6](../findings/t304_sloshing.md?plain=1#L6)
[^211]: [findings/t298_pump_profile.md, line 7](../findings/t298_pump_profile.md?plain=1#L7), [findings/t298_pump_profile.md, line 15](../findings/t298_pump_profile.md?plain=1#L15)
[^212]: [findings/t378_replay_audit.md, line 27](../findings/t378_replay_audit.md?plain=1#L27)
[^213]: [findings/t298_pump_profile.md, line 103](../findings/t298_pump_profile.md?plain=1#L103)
[^214]: [findings/t302_levers.md, line 12](../findings/t302_levers.md?plain=1#L12), [findings/t302_levers.md, line 92](../findings/t302_levers.md?plain=1#L92)
[^215]: [findings/t303_pump_precision.md, line 14](../findings/t303_pump_precision.md?plain=1#L14), [findings/t303_pump_precision.md, line 37](../findings/t303_pump_precision.md?plain=1#L37)
[^216]: [findings/t301_budget.md, line 12](../findings/t301_budget.md?plain=1#L12)
[^217]: [findings/t301_budget.md, line 18](../findings/t301_budget.md?plain=1#L18), [findings/t301_budget.md, line 19](../findings/t301_budget.md?plain=1#L19)
[^218]: [findings/t305_electrons.md, line 7](../findings/t305_electrons.md?plain=1#L7), [findings/t305_electrons.md, line 25](../findings/t305_electrons.md?plain=1#L25)
[^219]: [findings/t287_electrons.md, line 3](../findings/t287_electrons.md?plain=1#L3), [findings/t287_electrons.md, line 24](../findings/t287_electrons.md?plain=1#L24), [findings/t287_electrons.md, line 45](../findings/t287_electrons.md?plain=1#L45), [findings/t287_electrons.md, line 56](../findings/t287_electrons.md?plain=1#L56), [findings/t287_electrons.md, line 58](../findings/t287_electrons.md?plain=1#L58)
[^220]: [findings/t378_replay_audit.md, line 26](../findings/t378_replay_audit.md?plain=1#L26)
[^221]: [findings/t304_sloshing.md, lines 62–64](../findings/t304_sloshing.md?plain=1#L62-L64)
[^222]: [findings/t304_sloshing.md, line 6](../findings/t304_sloshing.md?plain=1#L6), [findings/t304_sloshing.md, line 64](../findings/t304_sloshing.md?plain=1#L64)
[^223]: [findings/t378_replay_audit.md, line 18](../findings/t378_replay_audit.md?plain=1#L18), [findings/t378_replay_audit.md, line 46](../findings/t378_replay_audit.md?plain=1#L46)
[^224]: [findings/t350_plant_ledger.md, line 93](../findings/t350_plant_ledger.md?plain=1#L93), [findings/t350_plant_ledger.md, line 96](../findings/t350_plant_ledger.md?plain=1#L96)
[^225]: [findings/t350_plant_ledger.md, line 98](../findings/t350_plant_ledger.md?plain=1#L98)
[^226]: [findings/t300_veto_check.md, line 14](../findings/t300_veto_check.md?plain=1#L14)
[^227]: [findings/t300_veto_check.md, line 110](../findings/t300_veto_check.md?plain=1#L110)
[^228]: [findings/t300_veto_check.md, line 108](../findings/t300_veto_check.md?plain=1#L108), [findings/t300_veto_check.md, line 109](../findings/t300_veto_check.md?plain=1#L109), [findings/t300_veto_check.md, line 110](../findings/t300_veto_check.md?plain=1#L110)
[^229]: [findings/t300_veto_check.md, line 15](../findings/t300_veto_check.md?plain=1#L15)
[^230]: [findings/t363_council19_screens.md, line 188](../findings/t363_council19_screens.md?plain=1#L188), [findings/t363_council19_screens.md, line 197](../findings/t363_council19_screens.md?plain=1#L197)
[^231]: [findings/t346_rf_anchor.md, line 3](../findings/t346_rf_anchor.md?plain=1#L3), [findings/t346_rf_anchor.md, line 6](../findings/t346_rf_anchor.md?plain=1#L6), [records/LAB_RECORD.md, line 460](../records/LAB_RECORD.md?plain=1#L460)
[^232]: [records/LAB_RECORD.md, line 498](../records/LAB_RECORD.md?plain=1#L498)
[^233]: [findings/t346_rf_anchor.md, line 33](../findings/t346_rf_anchor.md?plain=1#L33)
[^234]: [findings/t346_rf_anchor.md, line 12](../findings/t346_rf_anchor.md?plain=1#L12)
[^235]: [findings/t346_rf_anchor.md, line 33](../findings/t346_rf_anchor.md?plain=1#L33), [findings/t346_rf_anchor.md, line 34](../findings/t346_rf_anchor.md?plain=1#L34)
[^236]: [findings/t365_short_bends.md, line 7](../findings/t365_short_bends.md?plain=1#L7)
[^237]: [records/LAB_RECORD.md, line 1221](../records/LAB_RECORD.md?plain=1#L1221), [findings/t347_straight_throat.md, lines 3–6](../findings/t347_straight_throat.md?plain=1#L3-L6), [findings/t347_straight_throat.md, line 25](../findings/t347_straight_throat.md?plain=1#L25), [findings/t314_return_transport.md, line 5](../findings/t314_return_transport.md?plain=1#L5)
[^238]: [records/LAB_RECORD.md, line 406](../records/LAB_RECORD.md?plain=1#L406)
[^239]: [findings/t311_alpha_dwell.md, line 3](../findings/t311_alpha_dwell.md?plain=1#L3), [findings/t311_alpha_dwell.md, line 7](../findings/t311_alpha_dwell.md?plain=1#L7)
[^240]: [findings/t311_alpha_dwell.md, lines 18–20](../findings/t311_alpha_dwell.md?plain=1#L18-L20), [findings/t383_bend_alpha_checks.md, lines 93–106](../findings/t383_bend_alpha_checks.md?plain=1#L93-L106)
[^241]: [findings/t378_replay_audit.md, line 22](../findings/t378_replay_audit.md?plain=1#L22)
[^242]: [findings/t311_alpha_dwell.md, line 22](../findings/t311_alpha_dwell.md?plain=1#L22), [findings/t311_alpha_dwell.md, line 23](../findings/t311_alpha_dwell.md?plain=1#L23), [findings/t311_alpha_dwell.md, line 24](../findings/t311_alpha_dwell.md?plain=1#L24)
[^243]: [findings/t347_straight_throat.md, line 3](../findings/t347_straight_throat.md?plain=1#L3)
[^244]: [findings/t347_straight_throat.md, line 3](../findings/t347_straight_throat.md?plain=1#L3), [findings/t347_straight_throat.md, line 6](../findings/t347_straight_throat.md?plain=1#L6), [findings/t378_replay_audit.md, line 25](../findings/t378_replay_audit.md?plain=1#L25), [records/LAB_RECORD.md, line 489](../records/LAB_RECORD.md?plain=1#L489), [notes/forecast_calibration.md, line 85](../notes/forecast_calibration.md?plain=1#L85)
[^245]: [findings/t385_straight_throat_rate.md, lines 3–5](../findings/t385_straight_throat_rate.md?plain=1#L3-L5)
[^246]: [records/LAB_RECORD.md, line 1231](../records/LAB_RECORD.md?plain=1#L1231)
[^247]: [findings/t390_straight_throat_dwell.md, line 3](../findings/t390_straight_throat_dwell.md?plain=1#L3), [findings/t394_straight_throat_bracket.md, line 3](../findings/t394_straight_throat_bracket.md?plain=1#L3)
[^248]: [findings/t395_direct_slowing.md, line 11](../findings/t395_direct_slowing.md?plain=1#L11), [findings/t399_capped_trace.md, line 23](../findings/t399_capped_trace.md?plain=1#L23), [findings/t399_capped_trace.md, lines 90–94](../findings/t399_capped_trace.md?plain=1#L90-L94)
[^249]: [findings/t395_direct_slowing.md, line 11](../findings/t395_direct_slowing.md?plain=1#L11), [findings/t399_capped_trace.md, line 90](../findings/t399_capped_trace.md?plain=1#L90), [report/audit/code_review_7_t399_direct_trace.md, lines 70–72](audit/code_review_7_t399_direct_trace.md?plain=1#L70-L72), [report/audit/code_review_7_t399_direct_trace.md, line 86](audit/code_review_7_t399_direct_trace.md?plain=1#L86), [records/LAB_RECORD.md, line 1252](../records/LAB_RECORD.md?plain=1#L1252)
[^250]: [findings/t399_capped_trace.md, line 5](../findings/t399_capped_trace.md?plain=1#L5)
[^251]: [findings/t399_capped_trace.md, lines 23–39](../findings/t399_capped_trace.md?plain=1#L23-L39)
[^252]: [findings/t399_capped_trace.md, line 5](../findings/t399_capped_trace.md?plain=1#L5), [findings/t399_capped_trace.md, line 9](../findings/t399_capped_trace.md?plain=1#L9), [findings/t399_capped_trace.md, lines 14–17](../findings/t399_capped_trace.md?plain=1#L14-L17), [findings/t399_capped_trace.md, lines 93–94](../findings/t399_capped_trace.md?plain=1#L93-L94)
[^253]: [findings/t400_review_checks.md, line 3](../findings/t400_review_checks.md?plain=1#L3), [findings/t400_review_checks.md, lines 50–56](../findings/t400_review_checks.md?plain=1#L50-L56)
[^254]: [findings/t309_resonance.md, line 6](../findings/t309_resonance.md?plain=1#L6), [records/LAB_RECORD.md, line 1219](../records/LAB_RECORD.md?plain=1#L1219)
[^255]: [findings/t378_replay_audit.md, line 52](../findings/t378_replay_audit.md?plain=1#L52)
[^256]: [records/LAB_RECORD.md, line 427](../records/LAB_RECORD.md?plain=1#L427), [records/LAB_RECORD.md, line 1221](../records/LAB_RECORD.md?plain=1#L1221), [findings/t314_return_transport.md, line 3](../findings/t314_return_transport.md?plain=1#L3)
[^257]: [findings/t314_return_transport.md, line 5](../findings/t314_return_transport.md?plain=1#L5), [findings/t314_return_transport.md, line 7](../findings/t314_return_transport.md?plain=1#L7)
[^258]: [findings/t378_replay_audit.md, line 24](../findings/t378_replay_audit.md?plain=1#L24)
[^259]: [findings/t318_return_centring.md, line 15](../findings/t318_return_centring.md?plain=1#L15)
[^260]: [findings/t318_return_centring.md, line 20](../findings/t318_return_centring.md?plain=1#L20)
[^261]: [findings/t318_return_centring.md, line 9](../findings/t318_return_centring.md?plain=1#L9)
[^262]: [records/LAB_RECORD.md, line 1221](../records/LAB_RECORD.md?plain=1#L1221)
[^263]: [findings/t365_short_bends.md, line 7](../findings/t365_short_bends.md?plain=1#L7), [records/LAB_RECORD.md, line 477](../records/LAB_RECORD.md?plain=1#L477), [records/LAB_RECORD.md, line 1226](../records/LAB_RECORD.md?plain=1#L1226)
[^264]: [findings/t383_bend_alpha_checks.md, line 87](../findings/t383_bend_alpha_checks.md?plain=1#L87)
[^265]: [report/audit/evidence_for_release.md, line 22](audit/evidence_for_release.md?plain=1#L22), [findings/t339_qh_control.md, line 23](../findings/t339_qh_control.md?plain=1#L23), [findings/t339_qh_control.md, line 65](../findings/t339_qh_control.md?plain=1#L65), [findings/t339_qh_control.md, line 66](../findings/t339_qh_control.md?plain=1#L66), [report/audit/evidence_for_release.md, line 23](audit/evidence_for_release.md?plain=1#L23), [findings/t339_qh_control.md, line 24](../findings/t339_qh_control.md?plain=1#L24), [findings/t339_qh_control.md, line 179](../findings/t339_qh_control.md?plain=1#L179), [findings/t339_qh_control.md, line 180](../findings/t339_qh_control.md?plain=1#L180), [findings/t339_qh_control.md, line 181](../findings/t339_qh_control.md?plain=1#L181), [findings/t339_qh_control.md, line 182](../findings/t339_qh_control.md?plain=1#L182), [findings/t339_qh_control.md, line 189](../findings/t339_qh_control.md?plain=1#L189), [findings/t339_qh_control.md, line 190](../findings/t339_qh_control.md?plain=1#L190)
[^266]: [findings/t339_qh_control.md, line 354](../findings/t339_qh_control.md?plain=1#L354), [findings/t339_qh_control.md, line 3](../findings/t339_qh_control.md?plain=1#L3)
[^267]: [findings/t370_w7x_real_field.md, line 10](../findings/t370_w7x_real_field.md?plain=1#L10), [records/LAB_RECORD.md, line 481](../records/LAB_RECORD.md?plain=1#L481), [findings/t370_w7x_real_field.md, line 5](../findings/t370_w7x_real_field.md?plain=1#L5), [findings/t370_w7x_real_field.md, line 15](../findings/t370_w7x_real_field.md?plain=1#L15), [findings/t370_w7x_real_field.md, line 63](../findings/t370_w7x_real_field.md?plain=1#L63), [findings/t370_w7x_real_field.md, line 65](../findings/t370_w7x_real_field.md?plain=1#L65), [findings/t370_w7x_real_field.md, line 5](../findings/t370_w7x_real_field.md?plain=1#L5), [findings/t384_w7x_synchronised_orbits.md, line 3](../findings/t384_w7x_synchronised_orbits.md?plain=1#L3), [findings/t384_w7x_synchronised_orbits.md, line 7](../findings/t384_w7x_synchronised_orbits.md?plain=1#L7), [findings/t384_w7x_synchronised_orbits.md, lines 68–72](../findings/t384_w7x_synchronised_orbits.md?plain=1#L68-L72), [records/LAB_RECORD.md, line 495](../records/LAB_RECORD.md?plain=1#L495), [findings/t370_w7x_real_field.md, line 12](../findings/t370_w7x_real_field.md?plain=1#L12), [findings/t370_w7x_real_field.md, line 77](../findings/t370_w7x_real_field.md?plain=1#L77), [findings/t370_w7x_real_field.md, line 84](../findings/t370_w7x_real_field.md?plain=1#L84), [records/LAB_RECORD.md, line 481](../records/LAB_RECORD.md?plain=1#L481)
[^268]: [findings/direction_c_engineering_lessons.md, line 5](../findings/direction_c_engineering_lessons.md?plain=1#L5), [findings/README.md, line 7](../findings/README.md?plain=1#L7)
[^269]: [records/LAB_RECORD.md, line 442](../records/LAB_RECORD.md?plain=1#L442), [findings/t388_pulse_pinch_dipole.md, lines 65–72](../findings/t388_pulse_pinch_dipole.md?plain=1#L65-L72), [findings/t388_pulse_pinch_dipole.md, line 3](../findings/t388_pulse_pinch_dipole.md?plain=1#L3)
[^270]: [findings/t337_ion_leakage.md, line 7](../findings/t337_ion_leakage.md?plain=1#L7)
[^271]: [findings/t237_hill_stability.md, line 9](../findings/t237_hill_stability.md?plain=1#L9)
[^272]: [findings/t237_hill_stability.md, line 17](../findings/t237_hill_stability.md?plain=1#L17)
[^273]: [findings/t237_hill_stability.md, line 9](../findings/t237_hill_stability.md?plain=1#L9), [findings/t237_hill_stability.md, line 14](../findings/t237_hill_stability.md?plain=1#L14)
[^274]: [findings/t237_hill_stability.md, line 14](../findings/t237_hill_stability.md?plain=1#L14), [findings/t237_hill_stability.md, line 26](../findings/t237_hill_stability.md?plain=1#L26)
[^275]: [findings/t237_hill_stability.md, line 5](../findings/t237_hill_stability.md?plain=1#L5)
[^276]: [findings/t335_long_ellipse.md, line 3](../findings/t335_long_ellipse.md?plain=1#L3), [findings/t335_long_ellipse.md, line 9](../findings/t335_long_ellipse.md?plain=1#L9), [findings/t335_long_ellipse.md, lines 118–121](../findings/t335_long_ellipse.md?plain=1#L118-L121), [records/LAB_RECORD.md, line 1231](../records/LAB_RECORD.md?plain=1#L1231)
[^277]: [findings/t334_shell_equilibrium.md, line 64](../findings/t334_shell_equilibrium.md?plain=1#L64), [findings/t334_shell_equilibrium.md, line 103](../findings/t334_shell_equilibrium.md?plain=1#L103)
[^278]: [findings/t334_shell_equilibrium.md, line 10](../findings/t334_shell_equilibrium.md?plain=1#L10), [findings/t334_shell_equilibrium.md, line 11](../findings/t334_shell_equilibrium.md?plain=1#L11), [findings/t334_shell_equilibrium.md, line 78](../findings/t334_shell_equilibrium.md?plain=1#L78), [findings/t334_shell_equilibrium.md, line 86](../findings/t334_shell_equilibrium.md?plain=1#L86)
[^279]: [records/LAB_RECORD.md, line 446](../records/LAB_RECORD.md?plain=1#L446), [records/LAB_RECORD.md, line 1223](../records/LAB_RECORD.md?plain=1#L1223)
[^280]: [records/LAB_RECORD.md, line 915](../records/LAB_RECORD.md?plain=1#L915)
[^281]: [findings/bubble_confinement_law.md, line 38](../findings/bubble_confinement_law.md?plain=1#L38), [records/LAB_RECORD.md, line 915](../records/LAB_RECORD.md?plain=1#L915), [records/LAB_RECORD.md, line 245](../records/LAB_RECORD.md?plain=1#L245)
[^282]: [findings/bubble_confinement_law.md, line 40](../findings/bubble_confinement_law.md?plain=1#L40)
[^283]: [records/LAB_RECORD.md, line 916](../records/LAB_RECORD.md?plain=1#L916)
[^284]: [records/LAB_RECORD.md, line 925](../records/LAB_RECORD.md?plain=1#L925), [report/audit/evidence_for_release.md, line 122](audit/evidence_for_release.md?plain=1#L122)
[^285]: [findings/t334_stage1.json, lines 34–36](../findings/t334_stage1.json?plain=1#L34-L36)
[^286]: [report/audit/evidence_for_release.md, line 122](audit/evidence_for_release.md?plain=1#L122)
[^287]: [records/LAB_RECORD.md, line 246](../records/LAB_RECORD.md?plain=1#L246), [records/LAB_RECORD.md, line 927](../records/LAB_RECORD.md?plain=1#L927)
[^288]: [scripts/screen_closed_line_heirs.py, lines 32–33](../scripts/screen_closed_line_heirs.py?plain=1#L32-L33), [scripts/screen_closed_line_heirs.py, line 233](../scripts/screen_closed_line_heirs.py?plain=1#L233)
[^289]: [records/LAB_RECORD.md, line 927](../records/LAB_RECORD.md?plain=1#L927)
[^290]: [records/LAB_RECORD.md, line 1200](../records/LAB_RECORD.md?plain=1#L1200)
[^291]: [records/LAB_RECORD.md, line 1202](../records/LAB_RECORD.md?plain=1#L1202), [records/LAB_RECORD.md, line 1203](../records/LAB_RECORD.md?plain=1#L1203)
[^292]: [findings/t316_rotor_ash.md, line 3](../findings/t316_rotor_ash.md?plain=1#L3), [records/LAB_RECORD.md, line 1220](../records/LAB_RECORD.md?plain=1#L1220)
[^293]: [findings/t316_rotor_ash.md, line 81](../findings/t316_rotor_ash.md?plain=1#L81), [findings/t316_rotor_ash.md, line 132](../findings/t316_rotor_ash.md?plain=1#L132)
[^294]: [findings/t316_rotor_ash.md, line 18](../findings/t316_rotor_ash.md?plain=1#L18), [findings/t316_rotor_ash.md, line 20](../findings/t316_rotor_ash.md?plain=1#L20)
[^295]: [records/LAB_RECORD.md, line 445](../records/LAB_RECORD.md?plain=1#L445)
[^296]: [findings/t333_spin_supply.md, line 12](../findings/t333_spin_supply.md?plain=1#L12), [findings/t333_spin_supply.md, line 13](../findings/t333_spin_supply.md?plain=1#L13)
[^297]: [findings/t333_spin_supply.md, line 7](../findings/t333_spin_supply.md?plain=1#L7), [findings/t333_spin_supply.md, line 10](../findings/t333_spin_supply.md?plain=1#L10), [records/LAB_RECORD.md, line 1223](../records/LAB_RECORD.md?plain=1#L1223)
[^298]: [findings/t378_replay_audit.md, line 21](../findings/t378_replay_audit.md?plain=1#L21)
[^299]: [findings/t336_guide_field.md, line 4](../findings/t336_guide_field.md?plain=1#L4)
[^300]: [records/LAB_RECORD.md, line 448](../records/LAB_RECORD.md?plain=1#L448)
[^301]: [findings/t338_d_spin_wobble.md, line 19](../findings/t338_d_spin_wobble.md?plain=1#L19), [findings/t338_d_spin_wobble.md, line 21](../findings/t338_d_spin_wobble.md?plain=1#L21), [findings/t338_d_spin_wobble.md, line 24](../findings/t338_d_spin_wobble.md?plain=1#L24)
[^302]: [records/LAB_RECORD.md, line 1194](../records/LAB_RECORD.md?plain=1#L1194)
[^303]: [findings/zero_d_audit_T132.md, line 62](../findings/zero_d_audit_T132.md?plain=1#L62)
[^304]: [findings/direction_d_screens.md, line 16](../findings/direction_d_screens.md?plain=1#L16), [findings/t369_industry_power_checks.md, line 219](../findings/t369_industry_power_checks.md?plain=1#L219)
[^305]: [findings/t348_liner_cycle.md, line 67](../findings/t348_liner_cycle.md?plain=1#L67), [findings/t348_liner_cycle.md, line 102](../findings/t348_liner_cycle.md?plain=1#L102)
[^306]: [findings/t348_liner_cycle.md, line 24](../findings/t348_liner_cycle.md?plain=1#L24), [findings/t348_liner_cycle.md, line 102](../findings/t348_liner_cycle.md?plain=1#L102)
[^307]: [findings/t348_liner_cycle.md, line 14](../findings/t348_liner_cycle.md?plain=1#L14)
[^308]: [findings/t348_liner_cycle.md, lines 17–18](../findings/t348_liner_cycle.md?plain=1#L17-L18), [findings/t386_review4_checks.md, lines 44–70](../findings/t386_review4_checks.md?plain=1#L44-L70), [records/LAB_RECORD.md, line 497](../records/LAB_RECORD.md?plain=1#L497)
[^309]: [findings/direction_d_screens.md, line 7](../findings/direction_d_screens.md?plain=1#L7)
[^310]: [findings/direction_d_screens.md, line 11](../findings/direction_d_screens.md?plain=1#L11), [findings/direction_d_screens.md, line 13](../findings/direction_d_screens.md?plain=1#L13), [findings/direction_d_screens.md, line 14](../findings/direction_d_screens.md?plain=1#L14)
[^311]: [records/LAB_RECORD.md, line 1211](../records/LAB_RECORD.md?plain=1#L1211)
[^312]: [findings/t345_dense_line.md, line 33](../findings/t345_dense_line.md?plain=1#L33), [findings/t345_dense_line.md, line 34](../findings/t345_dense_line.md?plain=1#L34), [findings/t345_dense_line.md, line 36](../findings/t345_dense_line.md?plain=1#L36), [records/LAB_RECORD.md, line 956](../records/LAB_RECORD.md?plain=1#L956)
[^313]: [findings/t345_dense_line.md, line 5](../findings/t345_dense_line.md?plain=1#L5), [findings/t345_dense_line.md, line 10](../findings/t345_dense_line.md?plain=1#L10), [findings/t345_dense_line.md, line 11](../findings/t345_dense_line.md?plain=1#L11), [findings/t345_dense_line.md, lines 14–15](../findings/t345_dense_line.md?plain=1#L14-L15), [findings/t345_dense_line.md, line 22](../findings/t345_dense_line.md?plain=1#L22)
[^314]: [findings/t352_pulse_batch.md, line 28](../findings/t352_pulse_batch.md?plain=1#L28), [findings/t352_pulse_batch.md, line 77](../findings/t352_pulse_batch.md?plain=1#L77), [findings/t352_pulse_batch.md, line 84](../findings/t352_pulse_batch.md?plain=1#L84), [records/LAB_RECORD.md, line 497](../records/LAB_RECORD.md?plain=1#L497)
[^315]: [findings/t352_pulse_batch.md, line 28](../findings/t352_pulse_batch.md?plain=1#L28), [findings/t352_pulse_batch.md, line 84](../findings/t352_pulse_batch.md?plain=1#L84), [findings/t352_pulse_batch.md, line 97](../findings/t352_pulse_batch.md?plain=1#L97)
[^316]: [findings/t363_council19_screens.md, line 135](../findings/t363_council19_screens.md?plain=1#L135)
[^317]: [findings/t363_council19_screens.md, line 140](../findings/t363_council19_screens.md?plain=1#L140), [records/LAB_RECORD.md, line 1015](../records/LAB_RECORD.md?plain=1#L1015)
[^318]: [findings/t352_pulse_batch.md, line 27](../findings/t352_pulse_batch.md?plain=1#L27), [findings/t352_pulse_batch.md, line 65](../findings/t352_pulse_batch.md?plain=1#L65)
[^319]: [findings/t352_pulse_batch.md, line 29](../findings/t352_pulse_batch.md?plain=1#L29), [findings/t352_pulse_batch.md, line 116](../findings/t352_pulse_batch.md?plain=1#L116)
[^320]: [findings/t352_pulse_batch.md, line 103](../findings/t352_pulse_batch.md?plain=1#L103), [findings/t352_pulse_batch.md, lines 109–111](../findings/t352_pulse_batch.md?plain=1#L109-L111)
[^321]: [findings/t352_pulse_batch.md, line 32](../findings/t352_pulse_batch.md?plain=1#L32), [findings/t352_pulse_batch.md, line 159](../findings/t352_pulse_batch.md?plain=1#L159), [records/LAB_RECORD.md, line 482](../records/LAB_RECORD.md?plain=1#L482), [records/LAB_RECORD.md, line 1225](../records/LAB_RECORD.md?plain=1#L1225)
[^322]: [findings/t369_industry_power_checks.md, line 33](../findings/t369_industry_power_checks.md?plain=1#L33), [findings/t369_industry_power_checks.md, line 219](../findings/t369_industry_power_checks.md?plain=1#L219)
[^323]: [findings/t369_industry_power_checks.md, line 41](../findings/t369_industry_power_checks.md?plain=1#L41)
[^324]: [report/audit/evidence_for_release.md, line 19](audit/evidence_for_release.md?plain=1#L19)
[^325]: [records/LAB_RECORD.md, line 972](../records/LAB_RECORD.md?plain=1#L972)
[^326]: [findings/t352_pulse_batch.md, line 30](../findings/t352_pulse_batch.md?plain=1#L30)
[^327]: [findings/t379_loose_ends.md, line 7](../findings/t379_loose_ends.md?plain=1#L7)
[^328]: [findings/t379_loose_ends.md, line 7](../findings/t379_loose_ends.md?plain=1#L7), [findings/t379_loose_ends.md, line 9](../findings/t379_loose_ends.md?plain=1#L9), [findings/t379_loose_ends.md, line 14](../findings/t379_loose_ends.md?plain=1#L14), [findings/t379_loose_ends.md, line 18](../findings/t379_loose_ends.md?plain=1#L18)
[^329]: [findings/t379_loose_ends.md, line 3](../findings/t379_loose_ends.md?plain=1#L3)
[^330]: [records/LAB_RECORD.md, line 490](../records/LAB_RECORD.md?plain=1#L490)
[^331]: [findings/t363_council19_screens.md, line 59](../findings/t363_council19_screens.md?plain=1#L59)
[^332]: [findings/t363_council19_screens.md, line 64](../findings/t363_council19_screens.md?plain=1#L64), [findings/t363_council19_screens.md, line 65](../findings/t363_council19_screens.md?plain=1#L65), [findings/t363_council19_screens.md, line 66](../findings/t363_council19_screens.md?plain=1#L66), [findings/t363_council19_screens.md, line 67](../findings/t363_council19_screens.md?plain=1#L67), [findings/t363_council19_screens.md, line 69](../findings/t363_council19_screens.md?plain=1#L69)
[^333]: [scripts/t363_council19_screens.py, line 108](../scripts/t363_council19_screens.py?plain=1#L108), [scripts/t363_council19_screens.py, line 110](../scripts/t363_council19_screens.py?plain=1#L110), [scripts/t363_council19_screens.py, line 115](../scripts/t363_council19_screens.py?plain=1#L115), [findings/t363_council19_screens.md, line 22](../findings/t363_council19_screens.md?plain=1#L22), [findings/t363_council19_screens.md, line 76](../findings/t363_council19_screens.md?plain=1#L76), [report/audit/code_review_1_rates_ledger.md, line 50](audit/code_review_1_rates_ledger.md?plain=1#L50), [report/audit/code_review_1_rates_ledger.md, line 72](audit/code_review_1_rates_ledger.md?plain=1#L72)
[^334]: [findings/t363_council19_screens.md, line 82](../findings/t363_council19_screens.md?plain=1#L82)
[^335]: [findings/t363_council19_screens.md, line 78](../findings/t363_council19_screens.md?plain=1#L78), [records/LAB_RECORD.md, line 1226](../records/LAB_RECORD.md?plain=1#L1226)
[^336]: [findings/t340_qiu_centring.md, line 7](../findings/t340_qiu_centring.md?plain=1#L7), [findings/t340_qiu_centring.md, line 26](../findings/t340_qiu_centring.md?plain=1#L26)
[^337]: [findings/t340_qiu_centring.md, line 8](../findings/t340_qiu_centring.md?plain=1#L8), [findings/t340_qiu_centring.md, line 35](../findings/t340_qiu_centring.md?plain=1#L35), [findings/t340_qiu_centring.md, line 36](../findings/t340_qiu_centring.md?plain=1#L36), [findings/t340_qiu_centring.md, line 53](../findings/t340_qiu_centring.md?plain=1#L53)
[^338]: [findings/t340_qiu_centring.md, line 14](../findings/t340_qiu_centring.md?plain=1#L14), [findings/t340_qiu_centring.md, line 15](../findings/t340_qiu_centring.md?plain=1#L15)
[^339]: [findings/t373_linked_mirror_search.md, lines 72–76](../findings/t373_linked_mirror_search.md?plain=1#L72-L76), [findings/t373_linked_mirror_search.md, lines 100–110](../findings/t373_linked_mirror_search.md?plain=1#L100-L110)
[^340]: [findings/t373_linked_mirror_search.md, lines 7–8](../findings/t373_linked_mirror_search.md?plain=1#L7-L8)
[^341]: [findings/t391_linked_mirror_well.md, line 7](../findings/t391_linked_mirror_well.md?plain=1#L7)
[^342]: [findings/t391_linked_mirror_well.md, line 3](../findings/t391_linked_mirror_well.md?plain=1#L3), [findings/t396_well_replication.md, lines 55–60](../findings/t396_well_replication.md?plain=1#L55-L60), [findings/t396_well_replication.md, line 80](../findings/t396_well_replication.md?plain=1#L80)
[^343]: [findings/t391_linked_mirror_well.md, line 98](../findings/t391_linked_mirror_well.md?plain=1#L98)
[^344]: [findings/t397_linked_mirror_alphas.md, lines 55–66](../findings/t397_linked_mirror_alphas.md?plain=1#L55-L66)
[^345]: [findings/t397_linked_mirror_alphas.md, line 33](../findings/t397_linked_mirror_alphas.md?plain=1#L33)
[^346]: [records/LAB_RECORD.md, line 1242](../records/LAB_RECORD.md?plain=1#L1242), [records/LAB_RECORD.md, line 1245](../records/LAB_RECORD.md?plain=1#L1245)
[^347]: [records/LAB_RECORD.md, line 1245](../records/LAB_RECORD.md?plain=1#L1245)
[^348]: [findings/t355_council18_screens.md, line 179](../findings/t355_council18_screens.md?plain=1#L179)
[^349]: [findings/t355_council18_screens.md, line 180](../findings/t355_council18_screens.md?plain=1#L180), [findings/t355_council18_screens.md, line 181](../findings/t355_council18_screens.md?plain=1#L181), [findings/t355_council18_screens.md, line 184](../findings/t355_council18_screens.md?plain=1#L184)
[^350]: [findings/t369_industry_power_checks.md, line 145](../findings/t369_industry_power_checks.md?plain=1#L145), [findings/t369_industry_power_checks.md, line 147](../findings/t369_industry_power_checks.md?plain=1#L147)
[^351]: [findings/t388_pulse_pinch_dipole.md, line 114](../findings/t388_pulse_pinch_dipole.md?plain=1#L114), [findings/t388_pulse_pinch_dipole.md, lines 125–127](../findings/t388_pulse_pinch_dipole.md?plain=1#L125-L127), [findings/t388_pulse_pinch_dipole.md, line 156](../findings/t388_pulse_pinch_dipole.md?plain=1#L156)
[^352]: [records/LAB_RECORD.md, line 976](../records/LAB_RECORD.md?plain=1#L976)
[^353]: [records/LAB_RECORD.md, line 979](../records/LAB_RECORD.md?plain=1#L979)
[^354]: [records/LAB_RECORD.md, line 1015](../records/LAB_RECORD.md?plain=1#L1015), [records/LAB_RECORD.md, line 971](../records/LAB_RECORD.md?plain=1#L971), [records/LAB_RECORD.md, line 1225](../records/LAB_RECORD.md?plain=1#L1225)
[^355]: [records/LAB_RECORD.md, line 1016](../records/LAB_RECORD.md?plain=1#L1016), [records/LAB_RECORD.md, line 1230](../records/LAB_RECORD.md?plain=1#L1230)
[^356]: [scripts/t350_plant_ledger.py, line 149](../scripts/t350_plant_ledger.py?plain=1#L149), [report/audit/evidence_for_release.md, line 119](audit/evidence_for_release.md?plain=1#L119)
[^357]: [findings/t377_pulsed_purge.md, line 90](../findings/t377_pulsed_purge.md?plain=1#L90), [findings/t377_pulsed_purge.md, line 91](../findings/t377_pulsed_purge.md?plain=1#L91), [findings/t377_pulsed_purge.md, line 92](../findings/t377_pulsed_purge.md?plain=1#L92)
[^358]: [findings/t377_pulsed_purge.md, line 89](../findings/t377_pulsed_purge.md?plain=1#L89), [findings/t377_pulsed_purge.md, line 93](../findings/t377_pulsed_purge.md?plain=1#L93)
[^359]: [findings/t316_rotor_ash.md, line 3](../findings/t316_rotor_ash.md?plain=1#L3)
[^360]: [findings/t379_loose_ends.md, line 9](../findings/t379_loose_ends.md?plain=1#L9)
[^361]: [findings/t376_helium_debt_checks.md, line 3](../findings/t376_helium_debt_checks.md?plain=1#L3), [findings/t376_helium_debt_checks.md, line 36](../findings/t376_helium_debt_checks.md?plain=1#L36)
[^362]: [findings/t362_helium_debt.md, line 128](../findings/t362_helium_debt.md?plain=1#L128), [records/LAB_RECORD.md, line 1230](../records/LAB_RECORD.md?plain=1#L1230)
[^363]: [findings/t377_pulsed_purge.md, line 54](../findings/t377_pulsed_purge.md?plain=1#L54), [findings/t377_pulsed_purge.md, line 6](../findings/t377_pulsed_purge.md?plain=1#L6), [findings/t377_pulsed_purge.md, line 62](../findings/t377_pulsed_purge.md?plain=1#L62)
[^364]: [findings/t377_pulsed_purge.md, line 3](../findings/t377_pulsed_purge.md?plain=1#L3), [records/LAB_RECORD.md, line 492](../records/LAB_RECORD.md?plain=1#L492)
[^365]: [findings/t377_pulsed_purge.md, line 113](../findings/t377_pulsed_purge.md?plain=1#L113), [scripts/t377_pulsed_purge.py, line 619](../scripts/t377_pulsed_purge.py?plain=1#L619), [scripts/t377_pulsed_purge.py, line 627](../scripts/t377_pulsed_purge.py?plain=1#L627)
