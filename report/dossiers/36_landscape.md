# Where could a small computational lab add something to fusion research?

> **Scope** · 61 approaches and enabling topics, from magnetic traps to nuclear data[^1]\
> **Survey date** · 7 December 2026[^2]\
> **Scoring** · Weighted judgements of research opportunity on one workstation[^3]\
> **Remit** · We excluded tokamaks and stellarators as research programmes. We allowed stellarator controls. We later opened the industry review[^4]\
> **Status** · Preliminary[^5]

## In plain words

We ranked 61 fusion concepts and enabling topics by how much a small lab could learn on a single workstation using our ion-orbit and wave software.[^3] Our existing proton–boron mirror project topped the initial list.[^6] A later review turned up six inexpensive checks and tested what several published designs would require under our assumptions.[^7] The rankings remain preliminary.[^5]

Our existing proton–boron mirror project stayed at the top. The same wave code looked useful for ions bouncing in mirror ends, and following ions through a rotating magnetic field looked promising for much the same reason.[^8]

When we revisited the list, we had covered 23 questions and found 31 that needed tools or data we did not have. One narrow beam concept ran into the power needed to restore the beam, and six topics offered inexpensive checks.[^9] Wherever a published paper left an input unstated, we asked what value that operating point would require under our assumptions.[^10]

The [dossier index](#dossier-index-by-family) groups related work by family. The [published-design checks](#checks-against-published-designs) and [requirements table](#what-the-published-point-requires) follow the survey cards.

## Design

### How we scored the survey

We surveyed published literature and programme reports available at the start of the project (T-093), recording each concept’s fuel, reported performance, bottlenecks, proposed work, reusable software and sources.[^11] Publication counts were rough estimates, and company figures were treated as self-reported unless noted otherwise.[^12]

Each criterion was scored from 1 to 5, and the opportunity score was 2 × the weighted geometric mean.[^13]

|Field|Question|Weight[^14]|
|---|---|---|
|scope|How much room is there for discovery?|25%|
|payoff|How useful could a discovery be?|20%|
|cred|How credible is the underlying physics?|15%|
|fit|Could the workstation handle the calculation?|15%|
|align|How much of the lab's software could it reuse?|15%|
|excite|How interesting did the question look to the lab?|10%|

A mirror calculation could earn credit both for fitting on our workstation and for reusing code we already had—which helps explain the shortlist.[^13] These scores rank research opportunities for this lab, not a programme’s chance of success. The cards below keep the original historical scores and tie order.[^15]

### How to read the historical checklist

Early selection votes shortlisted niches and favoured newer approaches.[^16] We dropped a spherical tokamak proposal and added the diamagnetic bubble question.[^17] We withdrew one proposed control before running it and later allowed a stellarator check of our own methods.[^18]

![Figure C · What the survey covered](../figures/concept_map.svg)

**Figure C · What the survey covered.** The historical checklist marked five entries closed, 27 touched, 21 untouched, five excluded and three dropped.[^19] Closed includes parked variants, and touched can mean reading or work on a related problem, such as the charge balance used by analogy for electrostatic traps.[^20] The numbers lead to related work, including later paper checks on the Novatron mirror and the sheared-flow pinch in dossier 36.[^21] The table gives the issue in that work, such as rapid ion escape from the bubble, or the gap or scope decision recorded on the survey card.[^22]

Both counts cover the same 61 entries: the historical checklist tracks what we examined, while the later review asks which decisions we could still change. "Closed" includes parked variants, "Touched" includes reading and work on a related mechanism, and "Untouched" simply means the index found no dedicated check—it is not a verdict of failure.[^15] The family index below links closed and touched entries to the closest dossiers.

|Status|Entries|Where to look|
|---|---|---|
|Closed|5[^15]|Includes parked variants.|
|Touched|27[^15]|Includes related mechanisms and reading.|
|Untouched|21[^15]|See the individual gaps below and the later paper checks for OPN-04 and PIN-01.|
|Excluded|5[^15]|TOR-01 through TOR-05. The TOR-04 control appears in dossier [27](27_stellarator_controls.md).|
|Dropped|3[^15]|A2, A1 and S5. The early selection votes set these aside.|

### Dossier index by family

|Family|Survey entry|Closest work|
|---|---|---|
|Open traps|Gas-dynamic trap (OPN-01)|[06](06_blankets_and_products.md)|
|Open traps|Tandem mirrors and thermal barriers (OPN-02)|[01](01_plain_dt_tandem.md) and [02](02_sloshing_pumped_tandem.md)|
|Open traps|Centrifugal mirror (OPN-03)|[10](10_centrifugal_annulus.md)|
|Open traps|Magnetic cusps and Polywell (OPN-05)|[25](25_spherical_nulls_and_rings.md) and [30](30_cold_helium_door.md)|
|Open traps|Optimised mirrors and SLAM (OPN-07)|[12](12_linked_mirrors.md)|
|Open traps|Sloshing-ion stability (OPN-08)|[02](02_sloshing_pumped_tandem.md)|
|Open traps|Simple superconducting mirror (F1)|[06](06_blankets_and_products.md)|
|Open traps|Diamagnetic bubble (F2)|[33](33_diamagnetic_bubble.md)|
|Open traps|Rotating, multiple and wave plugs (S2b)|[07](07_anchors.md) and [11](11_passive_mirrors_and_dense_lines.md)|
|Open traps|Proton–boron alpha channelling (S3)|[28](28_open_pb11_mirror_ibw.md)–[30](30_cold_helium_door.md)|
|Toroidal and levitated|Reversed-field pinch (TOR-06)|[24](24_rfp_and_spheromak.md)|
|Toroidal and levitated|Spheromak (TOR-07)|[24](24_rfp_and_spheromak.md)|
|Toroidal and levitated|Beam-driven FRC (TOR-08)|[13](13_frc_static_and_shell.md)|
|Toroidal and levitated|Rotating-field drive (TOR-09)|[15](15_frc_necklace.md)|
|Toroidal and levitated|ELMO bumpy torus (TOR-10)|[09](09_compensated_bends.md) and [25](25_spherical_nulls_and_rings.md)|
|Toroidal and levitated|Levitated multipoles and compact torus injection (TOR-11)|[15](15_frc_necklace.md) and [26](26_levitated_dipole_and_openstar.md)|
|Toroidal and levitated|Levitated dipole (S1)|[26](26_levitated_dipole_and_openstar.md)|
|Pinches and liners|Theta pinch (PIN-03)|[23](23_theta_pinch_variants.md)|
|Pinches and liners|Magnetised liner fusion (PIN-05)|[22](22_liners_and_maglif.md)|
|Pinches and liners|Liner-compressed magnetised target (PIN-06)|[22](22_liners_and_maglif.md)|
|Pinches and liners|Plasma-jet compression (PIN-07)|[25](25_spherical_nulls_and_rings.md)|
|Pinches and liners|Merging and compressed FRCs (PIN-08)|[16](16_pulsed_frc_and_helion_comparison.md)|
|Pinches and liners|Liquid-metal walls (F3)|[22](22_liners_and_maglif.md)|
|Inertial and electrostatic|Electrostatic confinement, Penning traps and Orbitron (ICF-09)|[03](03_split_ridge_and_rings.md)|
|Cross-cutting|Thermal proton–boron balance (XC-01)|[30](30_cold_helium_door.md) and [34](34_alternative_fuels.md)|
|Cross-cutting|Deuterium–helium and catalysed deuterium cycles (XC-02)|[31](31_d3he_selective_plug.md) and [32](32_catalysed_dd.md)|
|Cross-cutting|Nuclear data gaps (XC-03)|[20](20_polarised_fuel.md) and [34](34_alternative_fuels.md)|
|Cross-cutting|Fusion–fission hybrids and neutron sources (XC-04)|[06](06_blankets_and_products.md)|
|Cross-cutting|Fusion-product cyclotron emission (XC-06)|[04](04_helium_exits.md) and [28](28_open_pb11_mirror_ibw.md)|
|Cross-cutting|Kinetic expander and direct conversion (N1)|[05](05_end_conversion.md)|
|Cross-cutting|Spin-aligned fuel (S4b)|[20](20_polarised_fuel.md)|
|Cross-cutting|Muon-catalysed fusion (EXO-01)|[35](35_muon_cycling.md)|

## Variant cards

### The 61 survey entries[^1]

Each heading shows the original opportunity score, and device names identify survey examples. Later checks apply only to their stated geometry and assumptions. The references point to the survey entry and the later inventory or completed audit. Code prefixes group open traps (OPN), toroidal devices (TOR), pinches (PIN), inertial and beam concepts (ICF), cross-cutting topics (XC) and exotic approaches (EXO); the remaining short codes mark individual survey proposals.

#### S3 · Proton–boron alpha channelling · 8.8[^23]

Fast helium nuclei born in fusion could excite ion Bernstein waves (short-wavelength plasma waves near multiples of the ion gyration frequency) in a mirror and hand their energy through those waves to fuel ions.[^24] **Closed.** Dossiers 28–30 trace the waves to the proposed receiver and examine the difficulty of removing spent helium selectively.[^23]

#### OPN-08 · Sloshing-ion stability · 8.8[^25]

Ions bouncing between mirror turning points leave a gap in the directions of motion they fill, which can drive cyclotron waves.[^26] **Touched.** Dossier 02 examines the charge needed to sustain the plug; predicting wave growth in a particular device requires its ion velocity distribution.[^25]

#### OPN-07 · Optimised mirrors and SLAM · 8.6[^27]

Shaping a mirror’s coils can reduce how fast bouncing particles drift across the magnetic field, even when the field varies around the axis.[^28] **Touched.** Dossier 12 covers SLAM-A coil clearance and the separate Qiu linked-mirror centring check.[^29] Those checks alone leave hot-particle retention open.[^27]

#### TOR-09 · Rotating-field drive · 8.5[^30]

A rotating magnetic field that reverses across the midplane can heat ions on repeated passes through a field-reversed configuration (FRC, a compact closed-field plasma ring).[^31] **Touched.** Dossier 15 checks whether single ions can meet the resonance condition; sustained operation still needs the plasma current profile.[^30]

#### F2 · Diamagnetic bubble · 8.4[^32]

Plasma pressure pushes the magnetic field out of the core, so ions cross a weak-field interior and meet a thin magnetic boundary.[^33] **Closed.** Dossier 33 follows the open, non-rotating trap, including the revised shell balance, and we allowed no assured saving in heat transport.[^32]

#### XC-01 · Thermal proton–boron balance · 8.3[^34]

Holding fuel ions hotter than electrons could raise the fusion rate while curbing X-rays emitted as electrons scatter off ions.[^35] **Closed.** Dossiers 30 and 34 cover our mirror and fuel survey; the closure applies to that mirror’s heating and helium balance.[^34]

#### S4b · Spin-aligned fuel · 8.3[^36]

Aligning nuclear spins alters fusion reactions, provided the alignment survives passage through magnetic field nulls and heating waves.[^37] **Closed.** Dossier 20 covers steady fuel supply; the pulsed case in dossier 22 still needs the magnetic field history during compression.[^36]

#### OPN-03 · Centrifugal mirror · 8.3[^38]

Fast rotation holds ions near the wide waist of a mirror because reaching the narrow ends means climbing inward towards the rotation axis.[^39] **Closed.** Dossier 10 accounts for the torque required to maintain rotation and the different loss rates of each species in our chosen fields.[^38]

#### F1 · Simple superconducting mirror · 8.3[^40]

Strong superconducting end magnets reflect fast ions in a straight chamber, where charge exchange with neutral gas can drain the trapped population.[^41] **Touched.** Dossier 06 covers the short beam-driven neutron source; the extra electrostatic barrier used in the tandem audit belongs under OPN-02.[^42]

#### S2b · Rotating, multiple and wave plugs · 7.8[^43]

Repeated magnetic throats or a travelling field along a mirror’s ends could push escaping particles back into the hot core.[^44] **Touched.** Dossiers 07 and 11 cover wave power and passive mirror chains; the calculated power costs depend on which wave or field ripple is imposed.[^43]

#### OPN-02 · Tandem mirrors and thermal barriers · 7.8[^42]

Hot electrons in end cells build an electric potential that holds fuel ions in the centre, with a low-density thermal barrier keeping the two electron populations apart.[^45] **Touched.** Dossiers 01 and 02 examine that potential and the cost of maintaining the barrier. Our published-point check compares an axial-only helium estimate against our thermal allowance at the corrected design point.[^46]

#### PIN-05 · Magnetised liner fusion · 7.7[^47]

A current pulse drives a cylindrical metal liner inwards, compressing magnetised fuel whose field can hold energetic helium nuclei near the burn region.[^48] **Touched.** Dossier 22 covers the spin question. Our published-point check compares electricity from simulated beryllium and aluminium demonstration shots against recharge energy under our conversion and recovery assumptions.[^49]

#### XC-06 · Fusion-product cyclotron emission · 7.6[^50]

Radio waves driven by fast fusion products could carry a signature of their motion to an edge probe.[^51] **Touched.** Dossiers 04 and 28 cover related wave excitation and escape; inferring a fast-ion population from a measured spectrum still needs calibration.[^50]

#### PIN-08 · Merging and compressed FRCs · 7.6[^52]

Merging plasma rings are compressed in a pulse, and their later expansion is meant to return energy to the electrical system by induction.[^53] **Touched.** Dossier 16 covers reaction rates, ion–electron energy exchange and bank recovery; closing a pulse balance requires energies from the same shot.[^52]

#### OPN-01 · Gas-dynamic trap · 7.6[^54]

In a long magnetic mirror, collisions keep refilling the escape paths out of the ends, and the expanding field beyond each throat affects electron cooling.[^55] **Touched.** Dossier 06 compares a beam heating a warm target against published fits for how long the trap holds plasma.[^54]

#### ICF-10 · Colliding beams and migma · 7.6[^56]

In a migma trap, circulating ion beams collide with one another. The beams concentrate ions near useful collision energies until scattering and drag spread or slow them.[^57] **Untouched.** Our review rejected only steady external restoration of narrow distributions where the minimum recirculating power needed to offset relaxation exceeds fusion power [Rider1997, abstract].[^9] Neutron sources serve a different purpose.[^56]

#### ICF-05 · Heavy-ion fusion · 7.6[^58]

Intense ion beams compress longitudinally while travelling through a neutralising plasma and must still focus tightly enough to compress the target.[^59] **Untouched.** We could frame a question about waves growing during flight, but assessing the target itself requires a model of beam focusing and energy deposition.[^58]

#### EXO-01 · Muon-catalysed fusion · 7.6[^60]

A negative muon pulls fuel nuclei close enough to fuse and can repeat the reaction if it escapes the helium nucleus left behind.[^61] **Touched.** Dossier 35 compares available cycles against production costs and checks whether a stuck muon can be stripped for reuse.[^60]

#### ICF-06 · Laser-driven proton–boron fusion · 7.5[^62]

In the proposed cascade, helium nuclei from fusion knock protons up to energies high enough to trigger further reactions in the target.[^63] **Untouched.** Testing this requires tracking the competition between scattering, slowing and fusion along particle paths; thermal reaction rates alone leave that unresolved.[^62]

#### S1 · Levitated dipole · 7.3[^64]

A floating superconducting coil confines plasma in a dipole field and absorbs heat from particles and radiation with no permanent support to carry cooling.[^65] **Touched.** Dossier 26 examines power, float duration and how much heat the coil can store between cooling intervals.[^64]

#### ICF-09 · Electrostatic confinement, Penning traps and Orbitron · 7.3[^66]

Electric fields repeatedly accelerate ions through a reaction zone, where scattering can broaden their energies and knock them off useful orbits.[^67] **Touched.** Dossier 03 offers only a charge-balance analogy; our proposed check needs simultaneous measurements of stored current, particle lifetime and fusion yield.[^66]

#### N1 · Kinetic expander and direct conversion · 7.2[^68]

An expanding magnetic field guides escaping ions towards electrical collectors or travelling waves that can convert their kinetic energy into electricity.[^69] **Touched.** Dossier 05 estimates the recovery efficiency a system would need; determining the true collector efficiency requires the measured energy distribution in the exhaust.[^68]

#### XC-03 · Nuclear data gaps · 7.1[^70]

Uncertain resonances and spin dependence in nuclear cross sections change the reaction rates assigned to hot fuel and non-thermal fast particles.[^71] **Touched.** Dossiers 20 and 34 examine how sensitive calculations are to those inputs; missing spin measurements still limit the comparison.[^70]

#### PIN-09 · Magnetised laser capsules · 7.1[^72]

A magnetic field embedded in a laser-compressed capsule could alter where fast helium deposits its energy and how much escapes along the field.[^73] **Untouched.** We could trace orbits in a prescribed field, but the calculation needs the history of both the implosion and the field inside it.[^72]

#### XC-02 · Deuterium–helium and catalysed deuterium cycles · 7.0[^74]

Deuterium–deuterium reactions produce helium-3 fuel directly and through the decay of tritium, which a plant would have to separate and store.[^75] **Touched.** Dossiers 31 and 32 track fuel inventory and reaction rates, and dossier 16 covers energy exchange in a pulsed application.[^74]

#### TOR-08 · Beam-driven FRC · 6.9[^76]

Neutral beams penetrate the plasma and turn into fast ions that heat the fuel and help drive the current reversing the magnetic field.[^77] **Touched.** Dossier 13 examines the demand on the beams. Our published-point check treats the quoted input as an injected-neutral ceiling to put a lower bound on stored energy divided by injected power.[^78]

#### OPN-04 · Novatron mirror–cusp · 6.6[^79]

An axisymmetric mirror with cusp-like ends raises the question of which ions stay trapped as they pass through regions of weak magnetic field.[^80] **Untouched.** The device orbit study remains unexamined. We reproduced the published confinement and plug-temperature examples, and our heating check bounds the weighted electron overlap affordable under external heating; true isolation and wave demand remain open.[^81]

#### ICF-04 · Shock ignition · 6.6[^82]

A late, intense laser pulse launches a shock into compressed fuel, where energetic electrons can either preheat the fuel early or help boost the pressure.[^83] **Untouched.** Finding when the shock reaches the centre and how it interacts with the implosion needs a radiation-hydrodynamics calculation.[^82]

#### ICF-03 · Fast ignition · 6.6[^84]

A short pulse creates energetic electrons or ions meant to deposit energy into a small spot of compressed fuel.[^85] **Untouched.** The required pulse energy depends on where those particles stop, and we lack a calculation of fast-particle energy deposition in fuel at those densities.[^84]

#### TOR-04 · Stellarator · 6.5[^86]

External coils twist the magnetic field around a torus, and the exact shape of that field decides which energetic particles can drift out.[^87] **Excluded.** We allowed a positive control in dossier 27; carrying a vacuum orbit check over to a plant requires that plant’s own field and wall.[^86]

#### PIN-01 · Sheared-flow Z-pinch · 6.3[^88]

An axial current pinches a plasma column inwards while a radially sheared flow is intended to suppress instabilities.[^89] **Untouched.** The checklist label predates our dedicated yield check. We checked FuZE pressure balance,[^90] and later inverted the FuZE neutron count assuming uniform ion temperature over the full column and integrating radially to infinity.[^91]

#### TOR-11 · Levitated multipoles and compact torus injection · 6.2[^92]

This entry grouped suspended magnetic rings, compact plasma-ring injection and the prospect of heating fuel to ignition by electrical resistance.[^93] **Touched.** Dossiers 15 and 26 cover moving rings and coil heating by analogy; injection efficiency and energy transport through ignition remain open.[^92]

#### XC-05 · Machine learning and design · 6.1[^94]

A solver that tracks how wave growth responds to its inputs could help pick frequencies and wavelengths for transferring fusion energy to fuel.[^95] **Untouched.** Validating a proposed controller requires records of how a device evolves and the range of adjustments its actuators can deliver.[^94]

#### TOR-06 · Reversed-field pinch · 6.0[^96]

Current flowing inside the plasma shapes a toroidal field that reverses near the edge, raising the question of how to keep that current going.[^97] **Touched.** Dossier 24 examines how much decay the proposed cycle can tolerate and when it can exhaust accumulated helium.[^96]

#### PIN-06 · Liner-compressed magnetised target · 6.0[^98]

An inward-moving liner does mechanical work on trapped plasma, heating it as the volume shrinks and energy flows between electrons and ions.[^99] **Touched.** Dossier 22 examines a liquid cycle. For shots LMC-9 and LMC-11, our published-point check compares temperature ratios inferred from filtered radiation against an ideal compression estimate from separately sampled core densities.[^100]

#### ICF-02 · Direct laser drive · 6.0[^101]

Laser beams hit the fuel capsule directly, so uneven illumination or energy exchange between beams can affect compression symmetry.[^102] **Untouched.** Our proposed wave calculation covered only part of that process; assessing a target requires measurements of driver coupling and implosion symmetry.[^101]

#### OPN-05 · Magnetic cusps and Polywell · 5.9[^103]

Magnetic cusps confine electrons to build an electrostatic well for ions, whose collisions can spread the energies chosen for fusion.[^104] **Touched.** Dossiers 25 and 30 cover related cusp and fuel questions; our review leaves ion replacement power open [Park2014, pp. 2 and 6–7].[^103]

#### PIN-07 · Plasma-jet compression · 5.7[^105]

Plasma jets converging from around a target must merge into a sufficiently uniform moving shell to compress the magnetised fuel inside.[^106] **Touched.** Dossier 25 covers heat leaking through the poles of a related layout; following the merging jets requires a multidimensional flow calculation.[^105]

#### PIN-04 · Staged gas-puff Z-pinch · 5.6[^107]

An electric current drives an outer liner towards a separate fuel target, with a shock intended to heat the fuel before peak compression.[^108] **Untouched.** We lack the radiation and shock histories as well as how mixing evolves across the moving boundary between liner and target.[^107]

#### A2 · Stellarator electron root · 5.5[^109]

This entry asked how reliably a radial electric field that balances electron and ion losses survives changes in assumed temperature profiles.[^110] **Dropped.** The second selection vote lowered its priority, and the fast-ion control in dossier 27 leaves electron and ion fluxes versus radial electric field unknown.[^109]

#### TOR-07 · Spheromak · 5.4[^111]

Internal plasma currents build a compact set of closed magnetic surfaces, and topping up that decaying current risks disrupting the surfaces that hold the plasma.[^112] **Touched.** Dossier 24 looks at a quiet coasting interval with the drive switched off and compares the decay time against the time needed to burn.[^111]

#### TOR-05 · Negative-triangularity tokamak · 5.3[^113]

Flipping the usual triangular cross-section of a tokamak plasma alters the conditions for turbulence, fast-ion retention and heat removal at the edge.[^114] **Excluded.** We kept this layout outside our research programme; assessing its exhaust requires calculations of edge transport and the divertor that takes the heat.[^113]

#### TOR-02 · Spherical tokamak · 5.3[^115]

A tight, apple-shaped torus leaves little space in the central column for the magnet and its neutron shielding.[^116] **Excluded.** We dropped the high-field fuel proposal in dossier 31, while dossier 21 looks at a related centre-post question; a driven equilibrium and exhaust calculation are still needed.[^115]

#### A1 · Divertor electron-tail spectroscopy · 5.3[^117]

Light emitted by atoms near the exhaust might reveal a small population of energetic electrons, if its signature can be separated from uncertain atomic rates.[^118] **Dropped.** The second selection vote lowered its priority; extracting that electron tail from measured light requires a collisional-radiative model we do not have.[^117]

#### PIN-03 · Theta pinch · 5.2[^119]

A fast-rising axial magnetic field induces an azimuthal current that compresses the plasma, while leaving hot fuel able to escape through the ends.[^120] **Touched.** Dossier 23 compares the work needed at the column ends against the time available for the compressed fuel to burn.[^119]

#### TOR-10 · ELMO bumpy torus · 5.1[^121]

The ELMO bumpy torus was designed to use hot electron rings for stability.[^122] **Touched.** Dossiers 09 and 25 cover related bend geometry and the radiation cost of rings when light escapes freely.[^121]

#### ICF-08 · Nanostructured targets and cluster explosions · 5.0[^123]

A laser strips electrons from tiny atomic clusters and the remaining ions repel each other, producing fast particles that can strike nearby fuel.[^124] **Untouched.** Estimating fusion yield per unit of laser energy requires the evolving ion energy distribution and how much material each ion crosses before stopping.[^123]

#### TOR-03 · Compact superconducting tokamak · 4.7[^125]

High-temperature superconductors enable strong fields in a compact torus, placing intense heat loads and neutron exposure close to the coils.[^126] **Excluded.** We excluded this layout; field strength and plasma pressure alone leave a plant’s achievable availability at power unknown.[^125]

#### PIN-02 · Dense plasma focus · 4.7[^127]

A pulsed discharge pinches plasma into a small, dense core where fast ions hitting surrounding material can add to the same neutron signal as hot thermal fuel.[^128] **Untouched.** Separating beam reactions from thermal ones requires measurements of where and when fast ions overlap the target.[^127]

#### S5 · Compact toroid and pinch stability maps · 4.6[^129]

These proposed maps would track particle velocity distributions across a high-pressure compact torus or pinch as instabilities grow.[^130] **Dropped.** The first selection vote retired this calculation on computing grounds; the simplified FRC tests in dossiers 13 and 14 leave nonlinear pinch and beam modes unresolved.[^129]

#### F3 · Liquid-metal walls · 4.5[^131]

A flowing liquid-metal surface could face the plasma directly if the film stays stable under magnetic forces and evaporation stays within limits.[^132] **Touched.** Dossier 22 covers the mechanical work of moving a liquid annulus, while free-surface flow and metal vapour remain outside our models.[^131]

#### EXO-02 · Lattice confinement · 4.5[^133]

Deuterium packed into a metal lattice can be struck by energetic recoil ions, while surrounding electrons may partially screen the electrical repulsion between nuclei.[^134] **Untouched.** Interpreting a measured yield requires independent measurements of electron screening and how quickly ions lose energy in the metal.[^133]

#### OPN-06 · Encapsulated ring cusp · 4.4[^135]

Internal coils form a compact magnetic trap with ring-shaped cusps where particles can leak out and carry away energy.[^136] **Untouched.** We found no matched ion-confinement and input-power data for this trap in the survey, so pricing that loss remains open.[^135]

#### ICF-07 · Projectile fusion · 4.4[^137]

A high-speed projectile strikes a target assembly that focuses the impact pressure onto a fuel capsule to compress it.[^138] **Untouched.** Knowing the kinetic energy supplied by the driver still leaves the pressure amplification and material mixing during impact undetermined.[^137]

#### EXO-06 · Laser-assisted tunnelling · 4.4[^139]

An intense oscillating laser field might alter the probability that approaching nuclei tunnel through their electrical barrier during the brief interval near the focus.[^140] **Untouched.** Evaluating this requires reaction dynamics in the strong field and the exposure during the pulse, neither of which appears in standard thermal rate tables.[^139]

#### XC-04 · Fusion–fission hybrids and neutron sources · 4.1[^141]

A fusion core supplies neutrons to a surrounding blanket where further nuclear reactions can release energy or change the nuclear fuel inventory.[^142] **Touched.** Dossier 06 examines the fusion driver and source modulation; working out what the blanket breeds requires a neutron-transport calculation.[^141]

#### TOR-01 · Conventional tokamak · 4.1[^143]

A large toroidal chamber combines external magnets with an internal plasma current to confine fuel while directing exhaust heat to a dedicated exhaust region.[^144] **Excluded.** We excluded this layout; we could estimate heat loads, but lacked predictions for disruptions and sustainable current.[^143]

#### ICF-01 · Indirect laser drive · 4.1[^145]

Lasers heat the inside of a small cavity whose thermal radiation compresses a fuel capsule, making driver efficiency and repeated target supply important.[^146] **Untouched.** Our electricity arithmetic from pulsed magnetic compression could be adapted here, but predicting the shot itself needs laser and target models.[^145]

#### EXO-04 · Antimatter-catalysed fusion · 3.8[^147]

The proposal uses antiproton annihilation to initiate fusion in a target, requiring antiprotons to be made, stored and delivered beforehand.[^148] **Untouched.** An energy balance requires a measured chain from antiproton production through storage and delivery to the fraction of energy coupled into the fuel.[^147]

#### EXO-05 · Sonofusion and pyroelectric fusion · 3.1[^149]

This entry grouped acoustic bubble collapse with pyroelectric fusion, where heating or cooling a crystal generates a voltage that accelerates ions into a target.[^150] **Untouched.** Assessing either route requires calibrated reaction yield, measured background and the full energy supplied over a complete cycle.[^149]

#### EXO-03 · Low-energy nuclear reactions · 2.6[^151]

This entry covered reports of heat from proposed low-energy nuclear processes and the possibility of testing a specific mechanism against ordinary explanations.[^152] **Untouched.** The missing evidence is reproducible heat paired with matching nuclear products measured in the same energy and material balance.[^151]

## What was tested

### Checks against published designs

We later opened industrial fusion designs for review.[^153] First, a desk review (T-374) asked which remaining questions could still change a decision on the available evidence; its hand estimates were left unchecked.[^9] Next, we audited the published arithmetic under the assumptions stated below (T-375).[^154] All page numbers below refer to the PDF editions, including cover sheets.

**Realta · thermal helium.** The published correction [Frank2026, pp. 1–3, Table 1] revises the operating point after a root-finding error.[^155] At that corrected 633 MW fusion point, our uniform-cylinder inventory, 5% thermal ash cap relative to the fuel inventory and assumption that every alpha particle thermalises allow a mean thermal helium residence time of 4.68 s.[^156] Our axial-only trace-helium calculation with ion collisions alone gives 7.10 and 12.4 s for two assumed vacuum field placements.[^157] Radial exhaust or the drift pumping proposed in [Frank2025, p. 18] could make up part or all of that gap.[^158] The corrected point also gives a gain of 7.03 against 7.0 and a voltage step of 69.1 against 70 kV.[^159]

**Pacific Fusion · electricity per pulse.** The study [Alexander2025, pp. 11 and 15, Table 1] reports simulated demonstration shots at 56 MA with 80 MJ stored, giving fusion yields of 109 MJ for beryllium and 380 MJ for aluminium.[^160] Assuming 40% thermal-to-electric conversion, no blanket energy multiplication (M = 1), ideal bank recharge and zero energy recovery, we obtain −36.4 MJ electric per beryllium shot and +72 MJ per aluminium shot before other plant loads.[^161] The authors discuss partial recapture on p. 8 and mention recovery on p. 25 without stating a fraction,[^162] and their separate plant scaling on p. 15 gives no stored energy from which to compute a plant balance.[^163]

**Novatron · plug heating.** We reproduced the published ion-confinement examples using combined electric and wave barriers, as well as the plug temperature ratios using the electric barrier alone [Scheffel2025, pp. 10–11, Eqs. 41–42 and 46].[^164] The authors define Q as fusion power divided by heating power (p. 5, Eq. 14) and give a central-cell example on p. 10, Eq. 43. Applying their p. 1 target of Q ≥ 30 to all heating gives a ceiling of 33.3 MW per GW of fusion.[^164] The connected electron population, its spatial profile and the wave power remain open.[^165]

**FuZE · neutron yield.** The paper [Zhang2019, pp. 1 and 4] describes the Fusion Z-pinch Experiment (FuZE) and infers an ion temperature of 1.1–1.3 keV from the measured neutron yield via Eq. 1.[^166] Applying the printed density profile over the full 50 cm column, integrating radially to infinity and assuming a uniform ion temperature gives 0.63–0.70 keV from the count uncertainty.[^167] A smaller hot zone or a different joint history of density and temperature could reconcile the two estimates.[^168]

**TAE · injected beam power.** The study [Gota2024, p. 7, Fig. 4] plots peak stored energy against injected neutral power in C-2W, TAE’s field-reversed device. Treating the roughly 20 MW input on p. 4 as an injected-neutral ceiling, we estimate stored energy divided by injected power to be at least about 0.65 ms at the roughly 13 kJ reported on pp. 2 and 6.[^169] That ratio is not a confinement time. Fig. 8(a) on p. 10 shows normalised injected current. We could not pair each bin with an absolute absorbed power.[^170]

**General Fusion · compression heating.** The study [Howard2026, p. 24, Table 2] infers electron temperatures using arrays of absolute extreme ultraviolet (AXUV) photodiodes. Their filters set different soft X-ray cut-offs [Howard2026, p. 12, Fig. 7]. Comparing the inferred final-to-initial temperature ratios with our ideal fixed-mass adiabatic compression ratios estimated from nearby core densities on p. 19 gives 57% of ideal for shot LMC-9 and 68% for shot LMC-11.[^171] Because the temperature and density diagnostics differ in sampling and timing, those ratios alone cannot isolate a heat-loss fraction.[^172]

### What the published point requires

We tested necessary conditions at the published operating points (T-388). We reserve the label “out of reach by this lab's accounting” for a shortfall of at least twofold across the entire stated parameter range and every admissible branch.[^173] The arithmetic for the hot-electron plugs, pulsed examples, pinch and dipole is verified, as are the fixed-bath calculations for the hot plugs; physical transfers and the corrected tandem calculation remain preliminary.[^174]

In the summary table below, each row applies only to the named requirement and conditions at the published operating point, under our accounting. Where both a requirement and an allowance exist, we show their ratio; where a missing input decides the outcome, we give the limit on that input.

|Requirement|What the point allows|Ratio|Class|
|---|---|---|---|
|High-field tandem · replace end losses, separated peaks in vacuum|11 mg/s[^175]|≥ 2.15× after favourable rounding[^176]|Out of reach by this lab's accounting|
|High-field tandem · central heat|≤ 216.60 MW with full beam return[^177]|Grid-sensitive for coincident peaks[^178]|Depends on peak placement and grid|
|High-field tandem · remove thermal helium|5% thermal helium relative to fuel[^179]|Axial-only arrival fraction ≤ 0.66935 or 0.57827[^180]|Depends on arrival and added removal|
|Hot-electron plugs · room for fuel at peak field|0.10 or 0.01 of central density[^181]|≥ 2.102× or 17.495× with filled rays[^182]|Out of reach by this lab's accounting|
|Hot-electron plugs · pay for electron heat exchange|Entire Q ≥ 30 heating budget[^183]|Weighted overlap ≤ 3.4022 × 10⁻⁵ or 5.7743 × 10⁻⁵[^183]|Depends on electron overlap|
|Hot-electron plugs · axial helium exhaust at full arrival|4.62 s[^184]|10.2×[^185]|Out of reach by this lab's accounting|
|Sheared-flow pinch · sustain a hot fill|75 cm hot length[^186]|Target yield per thermal fill 29[^186]|Depends on flow and replenishment|
|Magnetic implosion · recharge with 80% charging and zero return|109 MJ simulated beryllium yield[^187]|2.29×[^187]|Out of reach by this lab's accounting|
|Pulsed D–³He · one thermal fill of charged yield|Extrapolated lifetime in each geometry[^188]|Small 75.7–394×, large 1.13–9.81×|Small out of reach by this lab's accounting, large misses by 1.13–9.81×|
|Levitated dipole · store heat in flight|Gross mass and circular volume[^189]|Both designs within limits[^189]|Meets the gross storage test|

#### High-field tandem · fuel, heat and helium

For the high-field tandem, we modelled a uniform central cylinder with 2.5 u per ion, full beam penetration, no radial loss and no debit for fuel burn.[^190] For central heating, we credited full alpha and radio-frequency heating, taking a 160 kV electron reference and at most 216.60 MW available with full beam return.[^177]

|Voltage peak|Field|End-loss replacement[^191]|Central heat required[^177]|
|---|---|---|---|
|Separated from throat|Vacuum|27.9 mg/s|352 MW|
|Separated from throat|Pressure-reduced|23.5 mg/s|298 MW|
|At throat|Vacuum|17.4 mg/s|222 MW|
|At throat|Pressure-reduced|13.7–14.2 mg/s|176–182 MW|

An unchecked hand calculation using an illustrative scattering time gives about 10.8 mg/s [Frank2025, Eqs. 3.1–3.7], consistent with the listed 11 mg/s.[^175] How far our kinetic estimate sits above that depends on where the voltage rises and which collision time applies; the paper’s exact scattering convention and radial weighting remain unchecked.[^192]

Only the separated vacuum case is out of reach by this lab's accounting across favourable rounding on the two finer cut grids.[^176] With separated peaks and a pressure-reduced field, fuel supply misses by 1.88× at a favourable rounding corner; with coincident peaks, the pressure-reduced interval stays unresolved.[^193]

We used the fine cut grid with flight time for all rows except the final interval, which spans both finer grids with and without flight time.[^194] When peaks coincide, the vacuum heat result flips sides depending on the grid treatment, while the pressure-reduced result remains unresolved across both grids and flight conventions.[^178]

The calculation treats the two end plugs as uniform ellipsoids of 500 keV ions. Their combined volume uses the throat area, the throat-to-plug field ratio and the plug length.[^195] At full capture, collisional drag alone caps the density-weighted slowing integral at 1.341 times the vacuum reference or 0.848 times the pressure-reduced reference, and both ceilings drop in proportion to capture.[^196]

With separated peaks and all alpha births reaching an isotropic 63 keV handoff, our 5% thermal helium cap requires extra uniform removal of at least 0.0709 s⁻¹ in vacuum or 0.0904 s⁻¹ in the pressure-reduced field. If fuel leaves at the same fractional rate, replacing it costs another 6.19 or 7.89 mg/s respectively; perfectly selective exhaust saves only that extra fuel.[^197] With axial escape alone, the maximum fractions reaching the thermal bath are 0.66935 and 0.57827 respectively; with coincident peaks, both removal thresholds remain unresolved.[^180]

#### Hot-electron plugs · room at the throat

Both fuel heading towards the magnetic throat and fuel bouncing back occupy space at the density minimum. For the electric-barrier example [Scheffel2025, Eq. 46], we took mirror ratio R = 10[^198] and placed the minimum at peak field on the same flux tube.[^199] Those ions clear the magnetic throat before the electric barrier reflects them back through it.[^200] Assuming adiabatic motion and no upstream barrier, we filled all outward and returning central Maxwellian paths with E/Tᵢ < 5 and R sin²θ₀ ≤ 1.[^181]

|Plug density divided by minimum density|Required fraction of central density[^181]|Allowed fraction|Centre-to-throat drop in ion thermal units[^182]|Maximum local fraction left after filtering|
|---|---|---|---|---|
|10|≥ 0.21023|0.10|0–5.78862|47.566%|
|100|≥ 0.17495|0.01|0–8.71314|5.716%|

Both filled cases are out of reach by this lab's accounting across their respective drop ranges, so any filtering must cut the local density of this subset weighted by the time each path spends there.[^182] Moving the minimum into a weaker magnetic field can clear the first test and narrow the second miss to 1.68× over peak-to-local field ratios of 1–10.[^201]

#### Hot-electron plugs · external heating

Heat exchange between the plug and the core depends on where hot and cold electrons overlap. Our linearised estimate multiplies their densities across both plugs, weights that product by attenuation and angular connection, and divides by the central integral of density squared. Spending the entire Q ≥ 30 heating budget on this exchange caps the weighted overlap at 3.4022 × 10⁻⁵ for density ratio 10 and 5.7743 × 10⁻⁵ for density ratio 100.[^183]

If central heating [Scheffel2025, Eq. 43] is counted as an extra debit, those ceilings drop to 3.1020 × 10⁻⁵ and 5.2648 × 10⁻⁵. Any other external loads cut the allowance further, and heat transferred to the centre can be credited only once.[^202]

#### Hot-electron plugs · helium exhaust

At both density ratios, we held the D–T bath at 20 keV with a 30 keV handoff, density 10²⁰ m⁻³ and Coulomb logarithm 20.[^203] Even opening every pitch angle above the electric barrier leaves a mean axial exit time of about 47.0 s against 4.62 s allowed at full thermal arrival.[^184] Without extra removal, that 10.2× shortfall against our 5% thermal helium cap persists across 256–1,024 cell grid refinements and an independent integral.[^185]

Relying on axial exhaust alone requires a thermal arrival fraction ≤ 0.09822. At half arrival, extra removal must reach 0.087057 s⁻¹, rising to 0.19540 s⁻¹ at full arrival.[^204] At full arrival, exhausting fuel at the same fractional rate costs 61.5 MW/GW to reheat—a 1.85× miss against the Q = 30 external allowance. Adding burn replacement raises that bill to 68.4 MW/GW, putting this external-only case out of reach by this lab's accounting at 2.05× across refinements; alpha heating could pay this bill once.[^205]

#### Sheared-flow pinch · time in the hot column

For the separate instantaneous example [Shumlak2020, PDF p. 1], we reproduced the reported 3.1 TW to rounding at 3.12 TW using a flat profile, 2 MA current, 120 µm radius, 75 cm hot length and equal D–T at 32 keV. We took 29 as the target fusion yield per thermal fill, noting that the poster’s gain denominator is unclear.[^186]

The Bennett profile describes a pinch’s radial density in equilibrium. The maximum mean flow speed depends on how long fuel must stay hot and whether fresh fuel replaces it, and shorter hot lengths lower these speed ceilings.[^206]

|Density profile|Fuel supply|Required hot time|One exit|Two exits|
|---|---|---|---|---|
|Flat|Free replenishment|2.092 µs|358.50 km/s|179.25 km/s|
|Bennett|Free replenishment|6.276 µs|119.50 km/s|59.75 km/s|
|Flat|Isolated parcel|3.060 µs|245.09 km/s|122.54 km/s|
|Bennett|Isolated parcel|12.610 µs|59.48 km/s|29.74 km/s|

#### Magnetic implosion · recharging the bank

For the one-dimensional 56 MA simulations [Alexander2025, Table 1], we assumed 40% conversion, no blanket energy multiplication and no other plant loads. At the full 109 MJ beryllium yield, breaking even on the bank requires at least 45.5% electrical return with ideal charging, or 56.4% at 80% charging.[^187]

With zero bank return, ideal charging needs 183% of the simulated beryllium yield. At 80% charging, the required 250 MJ is 229% of that yield—out of reach by this lab's accounting at 2.29× for this fixed case.[^187] By contrast, with zero return the 380 MJ aluminium shot needs 52.6% of its simulated yield at ideal charging and 65.8% at 80% charging.[^207]

True yield retention and bank recovery decide the margin, with the discharge fraction entering only once. At the nominal floor of the separate 65 MA scaling (gain ≳ 7), charging efficiency ≥ 1/2.8 (about 35.7%) is enough even with zero return.[^208]

#### Pulsed D–³He · time to repay the thermal fill

For the two illustrative field-reversed configurations in Nicolas’s critique [Nicolas2026, pp. 3–7], we held the plasma state fixed at 20 T and 50/5 keV with full charged-particle deposition; the smaller geometry was taken from sketches.[^209]

Generating one thermal fill’s worth of charged fusion yield takes 20.1 ms in the small geometry and 21.9 ms in the large one. The small case is out of reach by this lab's accounting across both [Hoffman1993] scaling fits, the measured 52–74 µs anchor, deuterium-to-helium-3 rigidity scaling and both radius-ratio choices—a 75.7–394× miss.[^210] The large case requires 1.13–9.81× the extrapolated lifetime, an extra 2.52 ms even in the most favourable case.[^211]

Extrapolating from deuterium to a compressed D–³He mixture remains preliminary.[^212] [Dossier 16](16_pulsed_frc_and_helion_comparison.md) separates transport, radiation and bank recovery.[^213]

#### Levitated dipole · heat carried in flight

At 60% solid fraction with fully usable latent heat [Simpson2026b, Table 9], plant A requires at least 3.50234 m³ of neon and 15.64128 m³ of hot thermal store, while plant B requires 2.31425 and 5.41185 m³ respectively. Both designs pass the gross mass and circular volume checks in [dossier 26](26_levitated_dipole_and_openstar.md).[^189]

## What stopped it

Our later review turned up one narrow beam concept where restoring the beam cost more power than fusion could pay, along with 31 questions requiring tools or data we lacked.[^214] Each published-point result holds only under its stated conditions.[^173]

## What would reopen it

What is missing depends on the specific design point. For the hot-electron plug comparison, that means the connected electron population, its spatial profile and the wave power;[^165] for the levitated dipole, installed heat-storage capacity remains open.[^215]

## Corrections along the way

Our high-field tandem comparison uses the revised operating point published after a root-finding error [Frank2026, pp. 1–3, Table 1].[^155] For the levitated dipole, applying [Simpson2026b, Eq. 24] literally at the minimum volumes yields flight times of 33.2 and 32.3 min as a sensitivity check.[^215]

## Trace

Selection and remit follow V-01, V-02, D25, D50, D52, D55 and D56.[^216] Direct conversion dropped off the initial shortlist and later returned as a recovery question.[^68]

The survey workbook (T-093) holds the rankings[^5] and is built by `scripts/build_approach_sweep.py`.[^217] The survey entries, shortlist and historical score index preserve proposals as they stood. The revisit (T-374) is desk analysis,[^9] and the arithmetic audit (T-375) records the completed checks.[^218] See `scripts/t375_industry_audits.py`, `tests/test_t375_industry_audits.py` and `findings/t375_industry_audits.json`.[^219] The necessary-condition check (T-388) uses scripts/t388_frank_tandem.py, scripts/t388_hot_electron_tandem.py and scripts/t388_pulse_pinch_dipole.py.[^220]

The paper checks draw on [Frank2025] and its correction [Frank2026], [Alexander2025], [Scheffel2025], [Zhang2019], [Shumlak2020], [Nicolas2026], [Hoffman1993], [Simpson2026b], [Gota2024] and [Howard2026], while [Rider1997] and [Park2014] inform the survey’s beam and cusp questions. The survey has no separate hypothesis or proposal series; the entry IDs identify the original proposals.

[^1]: [sweep/README.md, line 3](../../sweep/README.md?plain=1#L3)
[^2]: [sweep/README.md, line 1](../../sweep/README.md?plain=1#L1)
[^3]: [sweep/README.md, line 3](../../sweep/README.md?plain=1#L3), [sweep/README.md, line 7](../../sweep/README.md?plain=1#L7)
[^4]: [records/LAB_RECORD.md, line 1222](../../records/LAB_RECORD.md?plain=1#L1222), [records/LAB_RECORD.md, line 1224](../../records/LAB_RECORD.md?plain=1#L1224), [records/LAB_RECORD.md, line 1227](../../records/LAB_RECORD.md?plain=1#L1227), [records/LAB_RECORD.md, line 1228](../../records/LAB_RECORD.md?plain=1#L1228)
[^5]: [records/LAB_RECORD.md, line 202](../../records/LAB_RECORD.md?plain=1#L202)
[^6]: [sweep/README.md, line 12](../../sweep/README.md?plain=1#L12)
[^7]: [records/LAB_RECORD.md, line 485](../../records/LAB_RECORD.md?plain=1#L485), [records/LAB_RECORD.md, line 499](../../records/LAB_RECORD.md?plain=1#L499)
[^8]: [sweep/README.md, line 12](../../sweep/README.md?plain=1#L12), [sweep/top_picks.json, line 7](../../sweep/top_picks.json?plain=1#L7), [sweep/top_picks.json, line 15](../../sweep/top_picks.json?plain=1#L15)
[^9]: [records/LAB_RECORD.md, line 485](../../records/LAB_RECORD.md?plain=1#L485)
[^10]: [records/LAB_RECORD.md, line 499](../../records/LAB_RECORD.md?plain=1#L499)
[^11]: [sweep/approaches_mcf_icf.json, line 3](../../sweep/approaches_mcf_icf.json?plain=1#L3), [sweep/approaches_crosscut.json, line 3](../../sweep/approaches_crosscut.json?plain=1#L3)
[^12]: [sweep/README.md, line 8](../../sweep/README.md?plain=1#L8)
[^13]: [sweep/README.md, line 7](../../sweep/README.md?plain=1#L7)
[^14]: [report/audit/evidence_for_release.md, line 27](../audit/evidence_for_release.md?plain=1#L27), [sweep/README.md, line 7](../../sweep/README.md?plain=1#L7)
[^15]: [report/audit/evidence_for_release.md, line 27](../audit/evidence_for_release.md?plain=1#L27)
[^16]: [records/LAB_RECORD.md, line 1143](../../records/LAB_RECORD.md?plain=1#L1143), [records/LAB_RECORD.md, line 1144](../../records/LAB_RECORD.md?plain=1#L1144)
[^17]: [records/LAB_RECORD.md, line 1197](../../records/LAB_RECORD.md?plain=1#L1197)
[^18]: [records/LAB_RECORD.md, line 1222](../../records/LAB_RECORD.md?plain=1#L1222), [records/LAB_RECORD.md, line 1224](../../records/LAB_RECORD.md?plain=1#L1224)
[^19]: [report/dossiers/36_landscape.md, lines 46–54](36_landscape.md?plain=1#L46-L54)
[^20]: [report/dossiers/36_landscape.md, line 46](36_landscape.md?plain=1#L46), [report/dossiers/36_landscape.md, line 181](36_landscape.md?plain=1#L181)
[^21]: [report/dossiers/36_landscape.md, line 205](36_landscape.md?plain=1#L205), [report/dossiers/36_landscape.md, line 221](36_landscape.md?plain=1#L221)
[^22]: [report/dossiers/33_diamagnetic_bubble.md, line 11](33_diamagnetic_bubble.md?plain=1#L11), [report/dossiers/36_landscape.md, line 165](36_landscape.md?plain=1#L165)
[^23]: [report/audit/evidence_for_release.md, line 31](../audit/evidence_for_release.md?plain=1#L31)
[^24]: [sweep/approaches_crosscut.json, line 3](../../sweep/approaches_crosscut.json?plain=1#L3)
[^25]: [report/audit/evidence_for_release.md, line 32](../audit/evidence_for_release.md?plain=1#L32)
[^26]: [sweep/approaches_mcf_icf.json, line 635](../../sweep/approaches_mcf_icf.json?plain=1#L635)
[^27]: [report/audit/evidence_for_release.md, line 33](../audit/evidence_for_release.md?plain=1#L33)
[^28]: [sweep/approaches_mcf_icf.json, line 607](../../sweep/approaches_mcf_icf.json?plain=1#L607)
[^29]: [records/LAB_RECORD.md, line 374](../../records/LAB_RECORD.md?plain=1#L374), [findings/t340_qiu_centring.md, line 1](../../findings/t340_qiu_centring.md?plain=1#L1)
[^30]: [report/audit/evidence_for_release.md, line 34](../audit/evidence_for_release.md?plain=1#L34)
[^31]: [sweep/approaches_mcf_icf.json, line 248](../../sweep/approaches_mcf_icf.json?plain=1#L248)
[^32]: [report/audit/evidence_for_release.md, line 35](../audit/evidence_for_release.md?plain=1#L35)
[^33]: [sweep/approaches_mcf_icf.json, line 469](../../sweep/approaches_mcf_icf.json?plain=1#L469)
[^34]: [report/audit/evidence_for_release.md, line 36](../audit/evidence_for_release.md?plain=1#L36)
[^35]: [sweep/approaches_crosscut.json, line 61](../../sweep/approaches_crosscut.json?plain=1#L61)
[^36]: [report/audit/evidence_for_release.md, line 37](../audit/evidence_for_release.md?plain=1#L37)
[^37]: [sweep/approaches_crosscut.json, line 32](../../sweep/approaches_crosscut.json?plain=1#L32)
[^38]: [report/audit/evidence_for_release.md, line 38](../audit/evidence_for_release.md?plain=1#L38)
[^39]: [sweep/approaches_mcf_icf.json, line 441](../../sweep/approaches_mcf_icf.json?plain=1#L441)
[^40]: [report/audit/evidence_for_release.md, line 39](../audit/evidence_for_release.md?plain=1#L39)
[^41]: [sweep/approaches_mcf_icf.json, line 357](../../sweep/approaches_mcf_icf.json?plain=1#L357)
[^42]: [report/audit/evidence_for_release.md, line 41](../audit/evidence_for_release.md?plain=1#L41)
[^43]: [report/audit/evidence_for_release.md, line 40](../audit/evidence_for_release.md?plain=1#L40)
[^44]: [sweep/approaches_mcf_icf.json, line 497](../../sweep/approaches_mcf_icf.json?plain=1#L497)
[^45]: [sweep/approaches_mcf_icf.json, line 414](../../sweep/approaches_mcf_icf.json?plain=1#L414)
[^46]: [report/audit/evidence_for_release.md, line 41](../audit/evidence_for_release.md?plain=1#L41), [findings/t375_industry_audits.md, line 22](../../findings/t375_industry_audits.md?plain=1#L22)
[^47]: [report/audit/evidence_for_release.md, line 42](../audit/evidence_for_release.md?plain=1#L42)
[^48]: [sweep/approaches_mcf_icf.json, line 798](../../sweep/approaches_mcf_icf.json?plain=1#L798)
[^49]: [report/audit/evidence_for_release.md, line 42](../audit/evidence_for_release.md?plain=1#L42), [findings/t375_industry_audits.md, line 23](../../findings/t375_industry_audits.md?plain=1#L23)
[^50]: [report/audit/evidence_for_release.md, line 43](../audit/evidence_for_release.md?plain=1#L43)
[^51]: [sweep/approaches_crosscut.json, line 145](../../sweep/approaches_crosscut.json?plain=1#L145)
[^52]: [report/audit/evidence_for_release.md, line 44](../audit/evidence_for_release.md?plain=1#L44)
[^53]: [sweep/approaches_mcf_icf.json, line 882](../../sweep/approaches_mcf_icf.json?plain=1#L882)
[^54]: [report/audit/evidence_for_release.md, line 45](../audit/evidence_for_release.md?plain=1#L45)
[^55]: [sweep/approaches_mcf_icf.json, line 386](../../sweep/approaches_mcf_icf.json?plain=1#L386)
[^56]: [report/audit/evidence_for_release.md, line 46](../audit/evidence_for_release.md?plain=1#L46)
[^57]: [sweep/approaches_mcf_icf.json, line 1184](../../sweep/approaches_mcf_icf.json?plain=1#L1184)
[^58]: [report/audit/evidence_for_release.md, line 47](../audit/evidence_for_release.md?plain=1#L47)
[^59]: [sweep/approaches_mcf_icf.json, line 1047](../../sweep/approaches_mcf_icf.json?plain=1#L1047)
[^60]: [report/audit/evidence_for_release.md, line 48](../audit/evidence_for_release.md?plain=1#L48)
[^61]: [sweep/approaches_crosscut.json, line 304](../../sweep/approaches_crosscut.json?plain=1#L304)
[^62]: [report/audit/evidence_for_release.md, line 49](../audit/evidence_for_release.md?plain=1#L49)
[^63]: [sweep/approaches_mcf_icf.json, line 1074](../../sweep/approaches_mcf_icf.json?plain=1#L1074)
[^64]: [report/audit/evidence_for_release.md, line 50](../audit/evidence_for_release.md?plain=1#L50)
[^65]: [sweep/approaches_mcf_icf.json, line 276](../../sweep/approaches_mcf_icf.json?plain=1#L276)
[^66]: [report/audit/evidence_for_release.md, line 51](../audit/evidence_for_release.md?plain=1#L51)
[^67]: [sweep/approaches_mcf_icf.json, line 1156](../../sweep/approaches_mcf_icf.json?plain=1#L1156)
[^68]: [report/audit/evidence_for_release.md, line 52](../audit/evidence_for_release.md?plain=1#L52)
[^69]: [sweep/approaches_crosscut.json, line 171](../../sweep/approaches_crosscut.json?plain=1#L171)
[^70]: [report/audit/evidence_for_release.md, line 53](../audit/evidence_for_release.md?plain=1#L53)
[^71]: [sweep/approaches_crosscut.json, line 118](../../sweep/approaches_crosscut.json?plain=1#L118)
[^72]: [report/audit/evidence_for_release.md, line 54](../audit/evidence_for_release.md?plain=1#L54)
[^73]: [sweep/approaches_mcf_icf.json, line 911](../../sweep/approaches_mcf_icf.json?plain=1#L911)
[^74]: [report/audit/evidence_for_release.md, line 55](../audit/evidence_for_release.md?plain=1#L55)
[^75]: [sweep/approaches_crosscut.json, line 91](../../sweep/approaches_crosscut.json?plain=1#L91)
[^76]: [report/audit/evidence_for_release.md, line 56](../audit/evidence_for_release.md?plain=1#L56)
[^77]: [sweep/approaches_mcf_icf.json, line 220](../../sweep/approaches_mcf_icf.json?plain=1#L220)
[^78]: [report/audit/evidence_for_release.md, line 56](../audit/evidence_for_release.md?plain=1#L56), [findings/t375_industry_audits.md, line 26](../../findings/t375_industry_audits.md?plain=1#L26)
[^79]: [report/audit/evidence_for_release.md, line 57](../audit/evidence_for_release.md?plain=1#L57)
[^80]: [sweep/approaches_mcf_icf.json, line 525](../../sweep/approaches_mcf_icf.json?plain=1#L525)
[^81]: [findings/t388_hot_electron_tandem.md, line 102](../../findings/t388_hot_electron_tandem.md?plain=1#L102), [report/audit/evidence_for_release.md, line 57](../audit/evidence_for_release.md?plain=1#L57), [findings/t375_industry_audits.md, line 24](../../findings/t375_industry_audits.md?plain=1#L24)
[^82]: [report/audit/evidence_for_release.md, line 58](../audit/evidence_for_release.md?plain=1#L58)
[^83]: [sweep/approaches_mcf_icf.json, line 1019](../../sweep/approaches_mcf_icf.json?plain=1#L1019)
[^84]: [report/audit/evidence_for_release.md, line 59](../audit/evidence_for_release.md?plain=1#L59)
[^85]: [sweep/approaches_mcf_icf.json, line 992](../../sweep/approaches_mcf_icf.json?plain=1#L992)
[^86]: [report/audit/evidence_for_release.md, line 60](../audit/evidence_for_release.md?plain=1#L60)
[^87]: [sweep/approaches_mcf_icf.json, line 84](../../sweep/approaches_mcf_icf.json?plain=1#L84)
[^88]: [report/audit/evidence_for_release.md, line 61](../audit/evidence_for_release.md?plain=1#L61)
[^89]: [sweep/approaches_mcf_icf.json, line 664](../../sweep/approaches_mcf_icf.json?plain=1#L664)
[^90]: [findings/t342_extrap_window.md, line 36](../../findings/t342_extrap_window.md?plain=1#L36)
[^91]: [report/audit/evidence_for_release.md, line 61](../audit/evidence_for_release.md?plain=1#L61), [findings/t375_industry_audits.md, line 25](../../findings/t375_industry_audits.md?plain=1#L25), [findings/t375_industry_audits.md, line 29](../../findings/t375_industry_audits.md?plain=1#L29)
[^92]: [report/audit/evidence_for_release.md, line 62](../audit/evidence_for_release.md?plain=1#L62)
[^93]: [sweep/approaches_mcf_icf.json, line 330](../../sweep/approaches_mcf_icf.json?plain=1#L330)
[^94]: [report/audit/evidence_for_release.md, line 63](../audit/evidence_for_release.md?plain=1#L63)
[^95]: [sweep/approaches_crosscut.json, line 277](../../sweep/approaches_crosscut.json?plain=1#L277)
[^96]: [report/audit/evidence_for_release.md, line 64](../audit/evidence_for_release.md?plain=1#L64)
[^97]: [sweep/approaches_mcf_icf.json, line 166](../../sweep/approaches_mcf_icf.json?plain=1#L166)
[^98]: [report/audit/evidence_for_release.md, line 65](../audit/evidence_for_release.md?plain=1#L65)
[^99]: [sweep/approaches_mcf_icf.json, line 827](../../sweep/approaches_mcf_icf.json?plain=1#L827)
[^100]: [report/audit/evidence_for_release.md, line 65](../audit/evidence_for_release.md?plain=1#L65), [findings/t375_industry_audits.md, line 27](../../findings/t375_industry_audits.md?plain=1#L27)
[^101]: [report/audit/evidence_for_release.md, line 66](../audit/evidence_for_release.md?plain=1#L66)
[^102]: [sweep/approaches_mcf_icf.json, line 965](../../sweep/approaches_mcf_icf.json?plain=1#L965)
[^103]: [report/audit/evidence_for_release.md, line 67](../audit/evidence_for_release.md?plain=1#L67)
[^104]: [sweep/approaches_mcf_icf.json, line 553](../../sweep/approaches_mcf_icf.json?plain=1#L553)
[^105]: [report/audit/evidence_for_release.md, line 68](../audit/evidence_for_release.md?plain=1#L68)
[^106]: [sweep/approaches_mcf_icf.json, line 854](../../sweep/approaches_mcf_icf.json?plain=1#L854)
[^107]: [report/audit/evidence_for_release.md, line 69](../audit/evidence_for_release.md?plain=1#L69)
[^108]: [sweep/approaches_mcf_icf.json, line 770](../../sweep/approaches_mcf_icf.json?plain=1#L770)
[^109]: [report/audit/evidence_for_release.md, line 70](../audit/evidence_for_release.md?plain=1#L70)
[^110]: [sweep/approaches_mcf_icf.json, line 113](../../sweep/approaches_mcf_icf.json?plain=1#L113)
[^111]: [report/audit/evidence_for_release.md, line 71](../audit/evidence_for_release.md?plain=1#L71)
[^112]: [sweep/approaches_mcf_icf.json, line 193](../../sweep/approaches_mcf_icf.json?plain=1#L193)
[^113]: [report/audit/evidence_for_release.md, line 72](../audit/evidence_for_release.md?plain=1#L72)
[^114]: [sweep/approaches_mcf_icf.json, line 139](../../sweep/approaches_mcf_icf.json?plain=1#L139)
[^115]: [report/audit/evidence_for_release.md, line 73](../audit/evidence_for_release.md?plain=1#L73)
[^116]: [sweep/approaches_mcf_icf.json, line 30](../../sweep/approaches_mcf_icf.json?plain=1#L30)
[^117]: [report/audit/evidence_for_release.md, line 74](../audit/evidence_for_release.md?plain=1#L74)
[^118]: [sweep/approaches_crosscut.json, line 198](../../sweep/approaches_crosscut.json?plain=1#L198)
[^119]: [report/audit/evidence_for_release.md, line 75](../audit/evidence_for_release.md?plain=1#L75)
[^120]: [sweep/approaches_mcf_icf.json, line 744](../../sweep/approaches_mcf_icf.json?plain=1#L744)
[^121]: [report/audit/evidence_for_release.md, line 76](../audit/evidence_for_release.md?plain=1#L76)
[^122]: [sweep/approaches_mcf_icf.json, lines 315–320](../../sweep/approaches_mcf_icf.json?plain=1#L315-L320), [sweep/approaches_mcf_icf.json, lines 304–306](../../sweep/approaches_mcf_icf.json?plain=1#L304-L306)
[^123]: [report/audit/evidence_for_release.md, line 77](../audit/evidence_for_release.md?plain=1#L77)
[^124]: [sweep/approaches_mcf_icf.json, line 1129](../../sweep/approaches_mcf_icf.json?plain=1#L1129)
[^125]: [report/audit/evidence_for_release.md, line 78](../audit/evidence_for_release.md?plain=1#L78)
[^126]: [sweep/approaches_mcf_icf.json, line 57](../../sweep/approaches_mcf_icf.json?plain=1#L57)
[^127]: [report/audit/evidence_for_release.md, line 79](../audit/evidence_for_release.md?plain=1#L79)
[^128]: [sweep/approaches_mcf_icf.json, line 716](../../sweep/approaches_mcf_icf.json?plain=1#L716)
[^129]: [report/audit/evidence_for_release.md, line 80](../audit/evidence_for_release.md?plain=1#L80)
[^130]: [sweep/approaches_mcf_icf.json, line 692](../../sweep/approaches_mcf_icf.json?plain=1#L692)
[^131]: [report/audit/evidence_for_release.md, line 81](../audit/evidence_for_release.md?plain=1#L81)
[^132]: [sweep/approaches_crosscut.json, line 224](../../sweep/approaches_crosscut.json?plain=1#L224)
[^133]: [report/audit/evidence_for_release.md, line 82](../audit/evidence_for_release.md?plain=1#L82)
[^134]: [sweep/approaches_crosscut.json, line 333](../../sweep/approaches_crosscut.json?plain=1#L333)
[^135]: [report/audit/evidence_for_release.md, line 83](../audit/evidence_for_release.md?plain=1#L83)
[^136]: [sweep/approaches_mcf_icf.json, line 580](../../sweep/approaches_mcf_icf.json?plain=1#L580)
[^137]: [report/audit/evidence_for_release.md, line 84](../audit/evidence_for_release.md?plain=1#L84)
[^138]: [sweep/approaches_mcf_icf.json, line 1103](../../sweep/approaches_mcf_icf.json?plain=1#L1103)
[^139]: [report/audit/evidence_for_release.md, line 85](../audit/evidence_for_release.md?plain=1#L85)
[^140]: [sweep/approaches_crosscut.json, line 440](../../sweep/approaches_crosscut.json?plain=1#L440)
[^141]: [report/audit/evidence_for_release.md, line 86](../audit/evidence_for_release.md?plain=1#L86)
[^142]: [sweep/approaches_crosscut.json, line 251](../../sweep/approaches_crosscut.json?plain=1#L251)
[^143]: [report/audit/evidence_for_release.md, line 87](../audit/evidence_for_release.md?plain=1#L87)
[^144]: [sweep/approaches_mcf_icf.json, line 3](../../sweep/approaches_mcf_icf.json?plain=1#L3)
[^145]: [report/audit/evidence_for_release.md, line 88](../audit/evidence_for_release.md?plain=1#L88)
[^146]: [sweep/approaches_mcf_icf.json, line 939](../../sweep/approaches_mcf_icf.json?plain=1#L939)
[^147]: [report/audit/evidence_for_release.md, line 89](../audit/evidence_for_release.md?plain=1#L89)
[^148]: [sweep/approaches_crosscut.json, line 388](../../sweep/approaches_crosscut.json?plain=1#L388)
[^149]: [report/audit/evidence_for_release.md, line 90](../audit/evidence_for_release.md?plain=1#L90)
[^150]: [sweep/approaches_crosscut.json, line 414](../../sweep/approaches_crosscut.json?plain=1#L414)
[^151]: [report/audit/evidence_for_release.md, line 91](../audit/evidence_for_release.md?plain=1#L91)
[^152]: [sweep/approaches_crosscut.json, line 361](../../sweep/approaches_crosscut.json?plain=1#L361)
[^153]: [records/LAB_RECORD.md, line 1228](../../records/LAB_RECORD.md?plain=1#L1228)
[^154]: [findings/t375_industry_audits.md, line 16](../../findings/t375_industry_audits.md?plain=1#L16)
[^155]: [findings/t375_industry_audits.md, line 40](../../findings/t375_industry_audits.md?plain=1#L40)
[^156]: [findings/t375_industry_audits.md, line 43](../../findings/t375_industry_audits.md?plain=1#L43), [findings/t375_industry_audits.md, line 7](../../findings/t375_industry_audits.md?plain=1#L7), [scripts/t375_industry_audits.py, line 86](../../scripts/t375_industry_audits.py?plain=1#L86)
[^157]: [findings/t375_industry_audits.md, line 22](../../findings/t375_industry_audits.md?plain=1#L22)
[^158]: [findings/t375_industry_audits.md, line 39](../../findings/t375_industry_audits.md?plain=1#L39), [findings/t375_industry_audits.md, line 7](../../findings/t375_industry_audits.md?plain=1#L7)
[^159]: [findings/t388_frank_tandem.md, line 9](../../findings/t388_frank_tandem.md?plain=1#L9)
[^160]: [report/audit/evidence_for_release.md, line 93](../audit/evidence_for_release.md?plain=1#L93), [findings/t375_industry_audits.md, line 8](../../findings/t375_industry_audits.md?plain=1#L8)
[^161]: [findings/t375_industry_audits.md, line 8](../../findings/t375_industry_audits.md?plain=1#L8), [findings/t375_industry_audits.md, line 23](../../findings/t375_industry_audits.md?plain=1#L23)
[^162]: [findings/t375_industry_audits.md, line 45](../../findings/t375_industry_audits.md?plain=1#L45)
[^163]: [findings/t375_industry_audits.md, line 45](../../findings/t375_industry_audits.md?plain=1#L45), [findings/t375_industry_audits.md, line 8](../../findings/t375_industry_audits.md?plain=1#L8)
[^164]: [findings/t375_industry_audits.md, line 24](../../findings/t375_industry_audits.md?plain=1#L24)
[^165]: [findings/t388_hot_electron_tandem.md, line 63](../../findings/t388_hot_electron_tandem.md?plain=1#L63)
[^166]: [findings/t375_industry_audits.md, line 25](../../findings/t375_industry_audits.md?plain=1#L25)
[^167]: [findings/t375_industry_audits.md, line 10](../../findings/t375_industry_audits.md?plain=1#L10), [findings/t375_industry_audits.md, line 29](../../findings/t375_industry_audits.md?plain=1#L29)
[^168]: [findings/t375_industry_audits.md, line 49](../../findings/t375_industry_audits.md?plain=1#L49), [findings/t375_industry_audits.md, line 10](../../findings/t375_industry_audits.md?plain=1#L10)
[^169]: [findings/t375_industry_audits.md, line 11](../../findings/t375_industry_audits.md?plain=1#L11), [findings/t375_industry_audits.md, line 26](../../findings/t375_industry_audits.md?plain=1#L26)
[^170]: [findings/t375_industry_audits.md, line 51](../../findings/t375_industry_audits.md?plain=1#L51), [scripts/t375_industry_audits.py, line 335](../../scripts/t375_industry_audits.py?plain=1#L335)
[^171]: [findings/t375_industry_audits.md, line 27](../../findings/t375_industry_audits.md?plain=1#L27), [scripts/t375_industry_audits.py, line 364](../../scripts/t375_industry_audits.py?plain=1#L364)
[^172]: [findings/t375_industry_audits.md, line 27](../../findings/t375_industry_audits.md?plain=1#L27), [notes/t375_fairness_check.md, lines 77–83](../../notes/t375_fairness_check.md?plain=1#L77-L83)
[^173]: [notes/t388_industry_viability_scope.md, lines 9–14](../../notes/t388_industry_viability_scope.md?plain=1#L9-L14)
[^174]: [findings/t388_hot_electron_tandem.md, line 3](../../findings/t388_hot_electron_tandem.md?plain=1#L3), [findings/t388_pulse_pinch_dipole.md, line 3](../../findings/t388_pulse_pinch_dipole.md?plain=1#L3), [findings/t388_frank_tandem.md, line 3](../../findings/t388_frank_tandem.md?plain=1#L3)
[^175]: [findings/t388_frank_tandem.md, line 12](../../findings/t388_frank_tandem.md?plain=1#L12), [report/audit/code_review_6a_t388_tandem.md, lines 96–102](../audit/code_review_6a_t388_tandem.md?plain=1#L96-L102)
[^176]: [findings/t388_frank_tandem.md, line 37](../../findings/t388_frank_tandem.md?plain=1#L37), [findings/t388_frank_tandem.md, line 75](../../findings/t388_frank_tandem.md?plain=1#L75), [report/audit/code_review_6a_t388_tandem.md, line 150](../audit/code_review_6a_t388_tandem.md?plain=1#L150)
[^177]: [findings/t388_frank_tandem.md, lines 30–33](../../findings/t388_frank_tandem.md?plain=1#L30-L33), [findings/t388_frank_tandem.md, line 39](../../findings/t388_frank_tandem.md?plain=1#L39), [findings/t388_frank_tandem.md, line 77](../../findings/t388_frank_tandem.md?plain=1#L77)
[^178]: [findings/t388_frank_tandem.md, lines 26–33](../../findings/t388_frank_tandem.md?plain=1#L26-L33), [findings/t388_frank_tandem.md, line 43](../../findings/t388_frank_tandem.md?plain=1#L43), [findings/t388_frank_tandem.md, line 77](../../findings/t388_frank_tandem.md?plain=1#L77)
[^179]: [findings/t388_frank_tandem.md, lines 58–67](../../findings/t388_frank_tandem.md?plain=1#L58-L67), [findings/t388_frank_tandem.md, line 81](../../findings/t388_frank_tandem.md?plain=1#L81)
[^180]: [findings/t388_frank_tandem.md, lines 62–65](../../findings/t388_frank_tandem.md?plain=1#L62-L65)
[^181]: [findings/t388_hot_electron_tandem.md, line 11](../../findings/t388_hot_electron_tandem.md?plain=1#L11), [findings/t388_hot_electron_tandem.md, line 17](../../findings/t388_hot_electron_tandem.md?plain=1#L17), [findings/t388_hot_electron_tandem.md, line 100](../../findings/t388_hot_electron_tandem.md?plain=1#L100)
[^182]: [findings/t388_hot_electron_tandem.md, line 19](../../findings/t388_hot_electron_tandem.md?plain=1#L19), [findings/t388_hot_electron_tandem.md, line 100](../../findings/t388_hot_electron_tandem.md?plain=1#L100)
[^183]: [findings/t388_hot_electron_tandem.md, lines 48–54](../../findings/t388_hot_electron_tandem.md?plain=1#L48-L54), [findings/t388_hot_electron_tandem.md, line 63](../../findings/t388_hot_electron_tandem.md?plain=1#L63), [findings/t388_hot_electron_tandem.md, line 102](../../findings/t388_hot_electron_tandem.md?plain=1#L102)
[^184]: [findings/t388_hot_electron_tandem.md, line 71](../../findings/t388_hot_electron_tandem.md?plain=1#L71), [findings/t388_hot_electron_tandem.md, line 87](../../findings/t388_hot_electron_tandem.md?plain=1#L87), [findings/t388_hot_electron_tandem.md, line 104](../../findings/t388_hot_electron_tandem.md?plain=1#L104)
[^185]: [findings/t388_hot_electron_tandem.md, line 85](../../findings/t388_hot_electron_tandem.md?plain=1#L85), [findings/t388_hot_electron_tandem.md, line 104](../../findings/t388_hot_electron_tandem.md?plain=1#L104)
[^186]: [findings/t388_pulse_pinch_dipole.md, lines 91–93](../../findings/t388_pulse_pinch_dipole.md?plain=1#L91-L93)
[^187]: [findings/t388_pulse_pinch_dipole.md, lines 131–138](../../findings/t388_pulse_pinch_dipole.md?plain=1#L131-L138), [findings/t388_pulse_pinch_dipole.md, line 158](../../findings/t388_pulse_pinch_dipole.md?plain=1#L158)
[^188]: [findings/t388_pulse_pinch_dipole.md, line 9](../../findings/t388_pulse_pinch_dipole.md?plain=1#L9), [findings/t388_pulse_pinch_dipole.md, line 25](../../findings/t388_pulse_pinch_dipole.md?plain=1#L25), [findings/t388_pulse_pinch_dipole.md, line 44](../../findings/t388_pulse_pinch_dipole.md?plain=1#L44), [findings/t388_pulse_pinch_dipole.md, line 150](../../findings/t388_pulse_pinch_dipole.md?plain=1#L150), [findings/t388_pulse_pinch_dipole.md, line 59](../../findings/t388_pulse_pinch_dipole.md?plain=1#L59), [findings/t388_pulse_pinch_dipole.md, line 150](../../findings/t388_pulse_pinch_dipole.md?plain=1#L150)
[^189]: [findings/t388_pulse_pinch_dipole.md, line 125](../../findings/t388_pulse_pinch_dipole.md?plain=1#L125), [findings/t388_pulse_pinch_dipole.md, line 156](../../findings/t388_pulse_pinch_dipole.md?plain=1#L156)
[^190]: [findings/t388_frank_tandem.md, lines 12–16](../../findings/t388_frank_tandem.md?plain=1#L12-L16), [findings/t388_frank_tandem.md, line 35](../../findings/t388_frank_tandem.md?plain=1#L35)
[^191]: [findings/t388_frank_tandem.md, lines 16–18](../../findings/t388_frank_tandem.md?plain=1#L16-L18), [findings/t388_frank_tandem.md, lines 26–33](../../findings/t388_frank_tandem.md?plain=1#L26-L33)
[^192]: [report/audit/code_review_6a_t388_tandem.md, lines 96–105](../audit/code_review_6a_t388_tandem.md?plain=1#L96-L105)
[^193]: [findings/t388_frank_tandem.md, line 37](../../findings/t388_frank_tandem.md?plain=1#L37), [findings/t388_frank_tandem.md, line 43](../../findings/t388_frank_tandem.md?plain=1#L43)
[^194]: [findings/t388_frank_tandem.md, line 20](../../findings/t388_frank_tandem.md?plain=1#L20), [findings/t388_frank_tandem.md, line 26](../../findings/t388_frank_tandem.md?plain=1#L26)
[^195]: [notes/t388_industry_viability_scope.md, lines 106–108](../../notes/t388_industry_viability_scope.md?plain=1#L106-L108), [findings/t388_frank_tandem.md, lines 47–54](../../findings/t388_frank_tandem.md?plain=1#L47-L54)
[^196]: [findings/t388_frank_tandem.md, lines 47–54](../../findings/t388_frank_tandem.md?plain=1#L47-L54), [findings/t388_frank_tandem.md, line 79](../../findings/t388_frank_tandem.md?plain=1#L79), [report/audit/code_review_6a_t388_tandem.md, line 134](../audit/code_review_6a_t388_tandem.md?plain=1#L134)
[^197]: [report/audit/code_review_6a_t388_tandem.md, lines 96–105](../audit/code_review_6a_t388_tandem.md?plain=1#L96-L105), [findings/t388_frank_tandem.md, lines 58–67](../../findings/t388_frank_tandem.md?plain=1#L58-L67), [findings/t388_frank_tandem.md, line 81](../../findings/t388_frank_tandem.md?plain=1#L81), [report/audit/code_review_6a_t388_tandem.md, line 153](../audit/code_review_6a_t388_tandem.md?plain=1#L153)
[^198]: [findings/t388_hot_electron_tandem.md, line 11](../../findings/t388_hot_electron_tandem.md?plain=1#L11)
[^199]: [findings/t388_hot_electron_tandem.md, line 17](../../findings/t388_hot_electron_tandem.md?plain=1#L17), [findings/t388_hot_electron_tandem.md, line 100](../../findings/t388_hot_electron_tandem.md?plain=1#L100)
[^200]: [findings/t388_hot_electron_tandem.md, line 17](../../findings/t388_hot_electron_tandem.md?plain=1#L17)
[^201]: [findings/t388_hot_electron_tandem.md, lines 40–42](../../findings/t388_hot_electron_tandem.md?plain=1#L40-L42)
[^202]: [findings/t388_hot_electron_tandem.md, lines 54–59](../../findings/t388_hot_electron_tandem.md?plain=1#L54-L59), [findings/t388_hot_electron_tandem.md, line 102](../../findings/t388_hot_electron_tandem.md?plain=1#L102)
[^203]: [findings/t388_hot_electron_tandem.md, line 9](../../findings/t388_hot_electron_tandem.md?plain=1#L9), [findings/t388_hot_electron_tandem.md, line 69](../../findings/t388_hot_electron_tandem.md?plain=1#L69)
[^204]: [findings/t388_hot_electron_tandem.md, line 75](../../findings/t388_hot_electron_tandem.md?plain=1#L75), [findings/t388_hot_electron_tandem.md, line 85](../../findings/t388_hot_electron_tandem.md?plain=1#L85), [findings/t388_hot_electron_tandem.md, line 104](../../findings/t388_hot_electron_tandem.md?plain=1#L104)
[^205]: [findings/t388_hot_electron_tandem.md, lines 87–96](../../findings/t388_hot_electron_tandem.md?plain=1#L87-L96)
[^206]: [findings/t388_pulse_pinch_dipole.md, lines 95–102](../../findings/t388_pulse_pinch_dipole.md?plain=1#L95-L102), [findings/t388_pulse_pinch_dipole.md, line 154](../../findings/t388_pulse_pinch_dipole.md?plain=1#L154)
[^207]: [findings/t388_pulse_pinch_dipole.md, lines 131–140](../../findings/t388_pulse_pinch_dipole.md?plain=1#L131-L140)
[^208]: [findings/t388_pulse_pinch_dipole.md, lines 142–144](../../findings/t388_pulse_pinch_dipole.md?plain=1#L142-L144), [findings/t388_pulse_pinch_dipole.md, line 158](../../findings/t388_pulse_pinch_dipole.md?plain=1#L158)
[^209]: [findings/t388_pulse_pinch_dipole.md, line 9](../../findings/t388_pulse_pinch_dipole.md?plain=1#L9), [findings/t388_pulse_pinch_dipole.md, line 25](../../findings/t388_pulse_pinch_dipole.md?plain=1#L25), [findings/t388_pulse_pinch_dipole.md, line 44](../../findings/t388_pulse_pinch_dipole.md?plain=1#L44)
[^210]: [findings/t388_pulse_pinch_dipole.md, line 150](../../findings/t388_pulse_pinch_dipole.md?plain=1#L150)
[^211]: [findings/t388_pulse_pinch_dipole.md, line 59](../../findings/t388_pulse_pinch_dipole.md?plain=1#L59), [findings/t388_pulse_pinch_dipole.md, line 150](../../findings/t388_pulse_pinch_dipole.md?plain=1#L150)
[^212]: [findings/t388_pulse_pinch_dipole.md, line 3](../../findings/t388_pulse_pinch_dipole.md?plain=1#L3), [findings/t388_pulse_pinch_dipole.md, line 61](../../findings/t388_pulse_pinch_dipole.md?plain=1#L61)
[^213]: [findings/t388_pulse_pinch_dipole.md, lines 59–61](../../findings/t388_pulse_pinch_dipole.md?plain=1#L59-L61), [findings/t388_pulse_pinch_dipole.md, lines 148–152](../../findings/t388_pulse_pinch_dipole.md?plain=1#L148-L152)
[^214]: [records/LAB_RECORD.md, line 485](../../records/LAB_RECORD.md?plain=1#L485), [records/LAB_RECORD.md, line 485](../../records/LAB_RECORD.md?plain=1#L485)
[^215]: [findings/t388_pulse_pinch_dipole.md, line 114](../../findings/t388_pulse_pinch_dipole.md?plain=1#L114), [findings/t388_pulse_pinch_dipole.md, line 127](../../findings/t388_pulse_pinch_dipole.md?plain=1#L127)
[^216]: [records/LAB_RECORD.md, line 1143](../../records/LAB_RECORD.md?plain=1#L1143), [records/LAB_RECORD.md, line 1144](../../records/LAB_RECORD.md?plain=1#L1144), [records/LAB_RECORD.md, line 1197](../../records/LAB_RECORD.md?plain=1#L1197), [records/LAB_RECORD.md, line 1222](../../records/LAB_RECORD.md?plain=1#L1222), [records/LAB_RECORD.md, line 1224](../../records/LAB_RECORD.md?plain=1#L1224), [records/LAB_RECORD.md, line 1227](../../records/LAB_RECORD.md?plain=1#L1227), [records/LAB_RECORD.md, line 1228](../../records/LAB_RECORD.md?plain=1#L1228)
[^217]: [sweep/README.md, line 6](../../sweep/README.md?plain=1#L6)
[^218]: [records/LAB_RECORD.md, line 486](../../records/LAB_RECORD.md?plain=1#L486)
[^219]: [findings/t375_industry_audits.md, line 64](../../findings/t375_industry_audits.md?plain=1#L64), [findings/t375_industry_audits.md, line 65](../../findings/t375_industry_audits.md?plain=1#L65), [findings/t375_industry_audits.md, line 66](../../findings/t375_industry_audits.md?plain=1#L66)
[^220]: [findings/t388_frank_tandem.md, line 3](../../findings/t388_frank_tandem.md?plain=1#L3), [findings/t388_hot_electron_tandem.md, line 5](../../findings/t388_hot_electron_tandem.md?plain=1#L5), [findings/t388_pulse_pinch_dipole.md, line 3](../../findings/t388_pulse_pinch_dipole.md?plain=1#L3)
