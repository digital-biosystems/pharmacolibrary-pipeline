# PKML reference — what a generated OSP simulation file has to contain

Working notes for `export/pkml.py` (not yet written). Everything here was read out of real
Open Systems Pharmacology files; fetch them with `fetch_reference.sh` and re-check any claim
below against them before relying on it.

There is **no published XSD**. The format is whatever the OSPSuite.Core .NET serializer
reads, so the reference files are the specification.

## 1. Reference files

| file | what it is | size | root `version` | `internalVersion` |
|---|---|---|---|---|
| `eventSim.pkml` | minimal MoBi sim: `Organism` → `blockA`/`blockB` compartments, a neighborhood transport, one molecule, one dosing-style event | 299 KB | 13 | 13 (MoBi 8.0) |
| `simple.pkml` | minimal MoBi sim in the modern layout, `A → B` reaction | 351 KB | **18** | 13 (MoBi 8.0) |
| `simple_v11.pkml` | same model, PK-Sim 11-era layout | 297 KB | 14 | 13 |
| `v12_Aciclovir.pkml` | real **PK-Sim 12.2** PBPK IV simulation | 7.4 MB | **18** | **80** |
| `IVBolus_mg.pkml` | MoBi `EventGroupBuildingBlock`: dosing application, params `Start time / Dose / DosePerBodyWeight / DrugMass` | 6 KB | — | 79 (PK-Sim 11.1) |
| `StdMolecule / StdObserver / StdPassive.pkml` | MoBi's shipped molecule / observer / passive-transport building blocks | 46–58 KB | — | 79 |
| `AllCalculationMethods.pkml` | the fixed, drug-independent calculation-methods blob | 258 KB | — | — |

`eventSim.pkml` is the closest thing published to a compartmental PK model: two compartments,
a first-order transport between them, and an event that changes an amount. No 1-/2-/3-compartment
empirical popPK `.pkml` exists in the OSP or esqLABS repos — PK-Sim is PBPK-only and MoBi ships
building blocks, not finished compartmental simulations. We generate ours.

## 2. Version stamps

`PK-Sim/src/PKSim.Core/ProjectVersions.cs` maps the `internalVersion` attribute of `<Creation>`:

```
79 = PK-Sim 11    80 = PK-Sim 12    81 = PK-Sim 13
```

The serialization version on the root element pairs with it: `<SimulationTransfer version="18">`
for PK-Sim 12, `version="19"` for 13, `14` for 11.

**To emit "a PK-Sim 12 file":** root `version="18"`, `<Creation … version="12.2" internalVersion="80">`.

OSPSuite.Core carries converters for older versions (`simple_v11.pkml` is a live test fixture),
so an older stamp still loads — but then the tooling rewrites it on save. Emit the target version.

## 3. File anatomy, and why this is tractable

Size breakdown of `eventSim.pkml` (298 KB total):

```
BuildConfiguration/AllCalculationMethods   269,333 B   ← fixed blob, identical in every file
Model/Root                                   6,751 B   ← the actual model
Model/FormulaCache                           2,591 B
SimulationSettings   4,370 | SpatialStructure 3,864 | Molecules  2,255
PassiveTransports    2,200 | EventGroups      1,668 | Observers  1,360
ParameterStartValues 1,552 | MoleculeStartValues 1,664 | Reactions  253
```

93% is a constant. The model-specific part is **~10 KB across 8 small building blocks**:
8 parameters and 2 formulas for a 2-compartment model. That is the part the generator writes.

## 4. Two layouts — pick v18

**v13/v14 (old, `eventSim.pkml`)**

```
SimulationTransfer
└─ Simulation
   ├─ BuildConfiguration
   │  ├─ Molecules, Observers, EventGroups, PassiveTransports, Reactions,
   │  │  SpatialStructure, ParameterStartValues, MoleculeStartValues, SimulationSettings
   │  └─ AllCalculationMethods            ← the blob
   ├─ Model (Root + FormulaCache)
   └─ Creation
```

**v18 (PK-Sim 12, `simple.pkml`, `v12_Aciclovir.pkml`)**

```
SimulationTransfer version="18"
└─ Simulation
   ├─ SimulationConfiguration
   │  ├─ SimulationSettings                (Solver CVODES, OutputSchema, OutputSelections)
   │  ├─ ModuleConfigurations
   │  │  └─ ModuleConfiguration  selectedInitialConditions=<id> selectedParameterValues=<id>
   │  │     └─ Module name=… mergeBehavior="Overwrite" isPKSimModule="0"
   │  │        └─ BuildingBlocks
   │  │           ├─ MoleculeBuildingBlock          ├─ SpatialStructure
   │  │           ├─ ReactionBuildingBlock          ├─ ObserverBuildingBlock
   │  │           ├─ PassiveTransportBuildingBlock  ├─ EventGroupBuildingBlock
   │  │           ├─ ParameterValuesBuildingBlock   └─ InitialConditionsBuildingBlock
   │  └─ AllCalculationMethods            ← the blob
   ├─ Model (Root + FormulaCache)
   ├─ Creation
   └─ EntitySources/All/SimulationEntitySource*    (provenance rows, see §8)
```

Renames from the old layout: `ParameterStartValues` → `ParameterValuesBuildingBlock`,
`MoleculeStartValues` → `InitialConditionsBuildingBlock`, and everything moves inside
`Module/BuildingBlocks`.

## 5. The building blocks, annotated

Excerpts are trimmed; ids shortened. Full files: `_osp_reference/` after `fetch_reference.sh`.

### SpatialStructure — the compartments

```xml
<SpatialStructure name="Organism" bbVersion="23">
  <GlobalMoleculeDependentProperties name="MoleculeProperties" mode="Logical" containerType="Molecule"/>
  <TopContainers>
    <Container name="Organism" mode="Logical" containerType="Organism">
      <Children>
        <Parameter name="Volume" dim="Volume" value="1" displayUnit="l"><Info flag="10" seq="1" ref="0" bb="2" group="65"/></Parameter>
        <Container name="MoleculeProperties" mode="Logical" containerType="Other"/>
        <Container name="blockA" mode="Physical" containerType="Compartment">
          <Children>
            <Container name="MoleculeProperties" mode="Logical" containerType="Other"/>
            <Parameter name="Volume"    dim="Volume" value="1"  displayUnit="l"/>
            <Parameter name="mol1init"  dim="Amount" value="10" displayUnit="µmol"/>
          </Children>
        </Container>
        <Container name="blockB" …/>   <!-- same shape, mol1init = 0 -->
      </Children>
    </Container>
  </TopContainers>
  <NeighborhoodsContainer name="Neighborhoods" mode="Logical" containerType="Other">
    <Children>
      <NeighborhoodBuilder name="nh_blockA_blockB" containerType="Neighborhood"
                           firstNeighbor="<id of blockA>" secondNeighbor="<id of blockB>">
        <Children><Container name="MoleculeProperties" containerType="Neighborhood">
          <Tags><Tag value="Neighborhood"/></Tags></Container></Children>
      </NeighborhoodBuilder>
    </Children>
  </NeighborhoodsContainer>
</SpatialStructure>
```

Ours: `Organism` → `Central` (+ `Peripheral1…Peripheral{ncmt-1}`, + `Depot` when oral).
`Volume` per compartment = `Vc` / `Vp[j]` in litres; depot volume irrelevant (amount-only) but
must exist. One `NeighborhoodBuilder` per transported pair: `Depot↔Central`, `Central↔Peripheral{j}`.
Every physical container needs its own `MoleculeProperties` child. Neighbors are referenced by
**element id**, not by path.

### Molecules — the drug

```xml
<MoleculeBuilder name="mol1" icon="DRUG" isFloating="1" quantityType="Drug" isXenobiotic="1"
                 dim="Amount" defaultStartFormula="<constFormulaId>" displayUnit="µmol">
  <Children>
    <Parameter name="Concentration" dim="Concentration (molar)" formula="<concFormulaId>" displayUnit="µmol/l"/>
  </Children>
  <UsedCalculationMethods>
    <UsedCalculationMethod category="DistributionCellular"     calculationMethod="No Calculation Method"/>
    <UsedCalculationMethod category="DiffusionIntCell"         calculationMethod="No Calculation Method"/>
    <UsedCalculationMethod category="DistributionInterstitial" calculationMethod="No Calculation Method"/>
    <UsedCalculationMethod category="IntestinalPermeability"   calculationMethod="No Calculation Method"/>
  </UsedCalculationMethods>
</MoleculeBuilder>
…
<Formula name="ConcFormula" dim="Concentration (molar)" formula="V&gt;0 ? M/V : 0">
  <Paths><Path path="0" as="1" dim="2"/><Path path="3" as="4" dim="5"/></Paths>
</Formula>
<ConstantFormula dim="Amount" value="0"/>
```

Ours: one molecule named after the drug. The four `No Calculation Method` entries are what
switches off all PBPK distribution machinery — keep them. `MoleculeProperties` inside each
compartment is where the per-compartment molecule parameters land.

**Molecular weight**: molecules are **molar (µmol)**, so mg→µmol needs MW. Take it from
`manifest.yaml: molecular_weight` (present, e.g. metformin `129.1636`); skip + flag records
without it. Alternatively dose in mg via the `IV Bolus (mg)` application, which owns the
`DrugMass` parameter and does the conversion itself.

### PassiveTransports — the ODE

```xml
<TransportBuilder name="mainTransport" dimension="Amount per time"
                  createProcessRateParameter="0" formula="<formulaId>" transportType="0">
  <Children><Parameter name="k" dim="Inversed time" value="1" displayUnit="1/min"/></Children>
  <SourceCriteria><DescriptorConditions><MatchTagCondition tag="blockA"/></DescriptorConditions></SourceCriteria>
  <TargetCriteria><DescriptorConditions><MatchTagCondition tag="blockB"/></DescriptorConditions></TargetCriteria>
  <MoleculeList forAll="1"/>
</TransportBuilder>
…
<Formula name="mainTransportFormula" dim="Amount per time" formula="k*(MA-MB)">
  <Paths><Path path="0" as="1" dim="2"/><Path path="3" as="4" dim="5"/><Path path="6" as="7" dim="2"/></Paths>
</Formula>
<StringMap>
  <Map s="SOURCE|mol1" id="0"/><Map s="MA" id="1"/><Map s="Amount" id="2"/>
  <Map s="mainTransport|k" id="3"/><Map s="k" id="4"/><Map s="Inversed time" id="5"/>
  <Map s="TARGET|mol1" id="6"/><Map s="MB" id="7"/>
</StringMap>
```

This is the whole mechanism: source/target are matched by **container tag**, and the formula
addresses the two amounts through the reserved paths `SOURCE|<molecule>` / `TARGET|<molecule>`.

Our transports, all in `Amount per time`, all one-way (`transportType="0"`, `MoleculeList forAll="1"`):

| transport | source → target | formula | rate parameter |
|---|---|---|---|
| absorption (oral) | `Depot` → `Central` | `ka * M_source` | `ka = ka` [1/min] |
| elimination | `Central` → (sink) | `k10 * M_source` | `k10 = CL/Vc` [1/min] |
| distribution out `j` | `Central` → `Peripheral{j}` | `kcp * M_source` | `kcp = Q[j]/Vc` |
| distribution in `j` | `Peripheral{j}` → `Central` | `kpc * M_source` | `kpc = Q[j]/Vp[j]` |

The reference's `k*(MA-MB)` is a bidirectional form; a symmetric `Q*(C_central - C_p)` written
once per pair is equivalent and halves the transport count — **decide this when writing the
emitter and check it against the SBML/Tellurium trace**, don't assume.

Elimination has no target compartment. Open question (§9): whether an OSP transport can drain to
nothing, or whether we need a `Excreted`/sink compartment, as PK-Sim does.

### EventGroups — the dose

`eventSim.pkml`'s event is a removal (`Time=10`, assign `0`), not a dose, but the shape is right:

```xml
<EventGroupBuilder name="removalEvent" containerType="EventGroup">
  <Children>
    <EventBuilder name="removalEventFromBlockA" oneTime="1" formula="<condFormulaId>">
      <Assignments>
        <EventAssignmentBuilder name="…_asst" useAsValue="0" dimension="Amount" formula="<valueFormulaId>">
          <ObjectPath path="0"/>          <!-- Organism|blockA|mol1 -->
        </EventAssignmentBuilder>
      </Assignments>
    </EventBuilder>
  </Children>
  <SourceCriteria><DescriptorConditions><MatchTagCondition tag="blockA"/></DescriptorConditions></SourceCriteria>
</EventGroupBuilder>
…
<Formula name="…_formula" formula="Time=10"><Paths><TimePath/></Paths></Formula>
<ConstantFormula dim="Amount" value="0"/>
```

For dosing, prefer MoBi's shipped `IV Bolus (mg).pkml` — a complete `EventGroupBuildingBlock`
with `Start time`, `Dose`, `DosePerBodySurfaceArea`, `DosePerBodyWeight`, `DrugMass`. Retarget
its application container at `Central` (IV) or `Depot` (oral) and set `Dose`. `useAsValue="0"`
means the assignment **adds** rather than replaces — which is what a dose does.

### Observers — plasma concentration

```xml
<ContainerObserverBuilder name="twice_mol1_blockB" dimension="Amount" formula="<id>">
  <ContainerCriteria><DescriptorConditions><MatchTagCondition tag="blockB"/></DescriptorConditions></ContainerCriteria>
  <MoleculeList forAll="0"><MoleculeNames><MoleculeNamesChild>mol1</MoleculeNamesChild></MoleculeNames></MoleculeList>
</ContainerObserverBuilder>
```

Ours: a `Concentration (molar)` (or mass) observer on `Central`, so `ospsuite::getAllQuantityPathsIn()`
exposes one obvious output path to plot against the other emitters' `Cc`. Note the molecule's own
`Concentration` parameter already exists — the observer is what makes it a selectable output.

### ParameterValues / InitialConditions (v18 names)

```xml
<ParameterStartValue name="Volume"   dimension="Volume" startValue="1"  displayUnit="l"><ContainerPath path="0"/></ParameterStartValue>
<ParameterStartValue name="mol1init" dimension="Amount" startValue="10" displayUnit="µmol"><ContainerPath path="0"/></ParameterStartValue>
…
<MoleculeStartValue name="mol1" dimension="Amount" startValue="NaN" formula="<id>" scaleDivisor="1"
                    isPresent="1" negativeValuesAllowed="0" displayUnit="µmol"><ContainerPath path="0"/></MoleculeStartValue>
```

Both blocks carry `spatialStructureId` / `moleculeBuildingBlockId` attributes pointing at the
other blocks' ids. Ours: `Volume` per compartment, `CL/Q/Vp/ka` rate parameters, and initial
amounts (0 everywhere; the dose arrives as an event, or as a non-zero `Central` initial for a
bolus if we skip the event route).

### SimulationSettings

`Solver` = `CVODES` with `Absolute tolerance 1E-09`, `Relative tolerance 1E-04`, `Use Jacobian 1`,
`H0 1E-10`, `HMin 0`, `HMax 60`, `MxStep 100000`; `OutputSchema/OutputInterval` with
`Start time` / `End time` [h] / `Resolution` [pts/h]; plus `OutputSelections`. Copy verbatim,
set `End time` from our `--stop-time` and select the Central concentration observer as output.

## 6. Ids

Every element carries `id="HHUpOT590E-ti4qSXdD0Pw"` — 22 chars, base64url of a 16-byte GUID with
padding stripped. Cross-references (`firstNeighbor`, `formula`, `changedEntity`, `sourceAmount`,
`targetAmount`, `spatialStructureId`, `selectedParameterValues`) are these ids, so the generator
needs one id allocator and a symbol table. Generate with:

```python
base64.urlsafe_b64encode(uuid.uuid4().bytes).decode().rstrip("=")
```

.NET's GUID byte order differs, but nothing reads meaning out of these — only identity.

## 7. String interning in formulas

Every `FormulaCache` interns its path strings:

```xml
<Formula id="…" name="mainTransportFormula" dim="Amount per time" formula="k*(MA-MB)">
  <Paths><Path path="0" as="1" dim="2"/></Paths>   <!-- ints index the StringMap -->
</Formula>
<StringMap><Map s="SOURCE|mol1" id="0"/><Map s="MA" id="1"/><Map s="Amount" id="2"/></StringMap>
```

`path` = object path, `as` = the alias used in the `formula` text, `dim` = dimension name — all
three are **integer references into the sibling `StringMap`**, which is local to that
`FormulaCache`. Note dimension names are interned strings too (`"Amount"`, `"Inversed time"`,
`"Concentration (molar)"`), and they must match OSP's dimension repository exactly.

Implementation: a small `FormulaCacheBuilder` that interns strings and hands back indices;
writing raw strings where an int is expected will not deserialize.

## 8. `Model/Root` and `EntitySources`

`Model/Root` is the **resolved** model — the building blocks already applied: containers with
`MoleculeAmount` children, `Neighborhood`s with concrete `Transport`s (`sourceAmount` /
`targetAmount` pointing at `MoleculeAmount` ids), `EventGroup`/`Event`/`EventAssignment` with
`changedEntity`, and its own `FormulaCache` whose formulas carry `origin="<builder formula id>"`.
Paths there are absolute and start with the simulation name: `simpleMobiEventSim|Organism|blockA|mol1`.

So the generator emits **both** the builders and the resolved model — the same structure twice,
at 6.7 KB for a 2-compartment model. `EntitySources` (v18) then maps each resolved entity path
back to its building block:

```xml
<SimulationEntitySource simulationEntityPath="Organism" buildingBlockName="Organism"
                        buildingBlockType="MoBiSpatialStructure" moduleName="Simple" sourcePath="Organism"/>
```

**Biggest open question (§9): can we ship builders only and let Core build the model on load?**
If yes, drop half the emitter. If no, generate `Root` by walking the same in-memory structure
a second time with a different visitor.

## 9. Open questions — settle these against ospsuite before writing much code

1. Is `Model/Root` required, or does Core rebuild it from the building blocks on load?
2. Does an elimination transport need a sink compartment, or can a transport have no target?
3. `k*(MA-MB)` symmetric transport per pair vs. two one-way transports — which reproduces our
   `Q/Vc`, `Q/Vp` micro-constants exactly?
4. Is `EntitySources` optional?
5. Are `bbVersion` values checked, or free-form?
6. Dose as an event (`IV Bolus (mg)` application) vs. a non-zero initial amount in `Central`.
   The event route also gives repeated dosing later.
7. Does `ospsuite` (rSharp, Linux) accept a file whose `internalVersion` is 80 but which was
   never written by PK-Sim?

Answer 1–7 empirically: emit a candidate, `ospsuite::loadSimulation()`, `runSimulation()`,
compare the trace with the SBML/Tellurium run of the same record.

## 10. Mapping from our parameter struct

`export.matlab.pk_params_from_record()` gives clinical units; OSP internals are **minutes**,
**litres**, **µmol**.

| our field | unit | OSP target | conversion |
|---|---|---|---|
| `Vc` | L | `Organism\|Central\|Volume` | — |
| `Vp[j]` | L | `Organism\|Peripheral{j+1}\|Volume` | — |
| `CL` | L/h | elimination `k10` [1/min] | `CL / Vc / 60` |
| `Q[j]` | L/h | `kcp`, `kpc` [1/min] | `Q/Vc/60`, `Q/Vp/60` |
| `ka` | 1/h | absorption `ka` [1/min] | `/60` |
| `Tlag` | h | application `Start time` [min] | `*60` |
| `F` | – | dose amount | `F * dose` into `Depot` |
| `dose` | mg | `DrugMass` [µmol] | `mg / MW * 1000` (MW from `manifest.yaml`) |
| `ncmt`, `route` | – | container + transport + application topology | — |
| `pk_model_id()` | – | `Simulation@name`, `Model/Root@name`, path prefix | — |

Apparent parameterizations (`CL/F`, `V/F`) have no mechanistic meaning in PK-Sim: emit with
`F = 1` and carry the existing `deviation.json` note, exactly as the Modelica path does.
