**Study protocol for three preregistered cross-domain tests of an outward scale ladder: BioBand, EarthG, and T3/T3B**

Kent Nimmo

Independent researcher; Absolute Relativity Project

Contact: absoluterelativityproject@gmail.com

ORCID: 0009-0003-8503-8891

Word count: ≈10,600 (main text incl. tables; excluding references and appendices)

# Abstract

**Background:** Cross-domain theory tests are vulnerable to hindsight flexibility (definition drift, estimator switching, selective reporting), especially when the target framework is unfamiliar or controversial. Registered Reports and protocol papers reduce these risks by allowing review of decision objects and analysis plans before outcomes are known.

**Objective:** To preregister three decision objects and their associated analysis pipelines for the AR Initial Plan outward suite (BioBand, EarthG, T3/T3B), including explicit falsifiers, finite sensitivity grids, and an audit-ready artifact chain; and to provide a transferable template for preregistering cross-domain observational test suites where convention sensitivity is a major source of flexibility.

**Methods:** We specify snapshot-level invariants (Stage 0), per-module freezes of datasets and estimators immediately before core runs (Stage 1), and preregistered swap grids for convention sensitivity (Stage 2). A single set of declared physical constants, under explicit read-typing rules, generates all three decision objects without fitting: UGM (a geometric-mean hinge scale) and two downstream outward links yielding the three modules. We define a minimal set of core tokens and derived constants, a one-page closure sheet with identity audits, and a strict control-versus-diagnostic firewall to prevent post hoc tuning.

**Dissemination:** Each module yields a domain-facing Stage-2 results manuscript plus a verifiable release bundle (data/code/manifests). Null or negative outcomes are released under identical standards. Submission outcomes and revisions are recorded in policy-aware decision bundles so the research record remains auditable regardless of journal decisions.

**Registration and availability:** The protocol text, templates, claim registry excerpt, and release notes will be archived on a DOI-minting repository and mapped to a hash-indexed artifacts index.

Keywords: preregistration; outward context ladder; research integrity; reproducible computational research; falsifiability; observational pipelines; open science; study protocol

+-----------------------------------------------------------------------+
| **Box 1. Locked commitments at a glance**                             |
|                                                                       |
| -   Stage 0 (this manuscript): core token definitions; read-typing    |
|     rule (depth vs span); closure identities; fork discipline; and    |
|     minimum artifact chain for each claim.                            |
|                                                                       |
| -   Stage 1 (per module, before core runs): dataset snapshots and     |
|     selection cuts; estimator definitions; decision thresholds; and   |
|     the full sensitivity grid declared in a Controls Pack.            |
|                                                                       |
| -   Stage 2 (analysis execution): only preregistered swaps are        |
|     permitted; adding a new swap axis or changing meaning creates a   |
|     new fork with new identifiers.                                    |
|                                                                       |
| -   Control-versus-diagnostic firewall: diagnostics may be reported,  |
|     but may not determine control choices, thresholds, or which       |
|     results are considered primary.                                   |
|                                                                       |
| -   Negative-results commitment: null/negative outcomes are released  |
|     with the same artifact chain as positive outcomes.                |
+=======================================================================+
+-----------------------------------------------------------------------+

# 1. Introduction

Multi-domain theory testing is difficult to evaluate and easy to overfit. When a single framework makes claims spanning multiple literatures, the combined flexibility can produce convincing narratives that are not, in practice, constrained: definitions shift; estimators change; boundary conventions are swapped; and only the most favorable analytic choices appear in the final write-up. These risks are well documented as 'researcher degrees of freedom' and outcome-switching problems (Kerr, 1998; Simmons et al., 2011), and they are amplified when the underlying theory is not yet broadly shared by a field.

Registered Reports and protocol papers address this failure mode by decoupling publication decisions from outcome direction. Reviewers evaluate whether the proposed decision objects, datasets, estimators, and falsifiers are informative and rigorously specified before results exist (Chambers, 2013; Nosek and Lakens, 2014). For computational and observational work, this approach complements reproducible research practices (Peng, 2011; Munafò et al., 2017) and modern data stewardship norms (Wilkinson et al., 2016).

This manuscript is a Stage-1-style protocol for the 'AR Initial Plan' outward suite — a preregistered three-module test suite designed to evaluate a small set of scale-linked predictions derived from a cross-domain framework ('Absolute Relativity', AR). The goal of this paper is not to persuade reviewers that AR is true. The goal is to (i) freeze the decision objects and analysis plans for three tests, (ii) specify explicit refuters and finite sensitivity grids, and (iii) establish an audit-ready dissemination pipeline such that outcomes — supportive, null, or negative — can be evaluated without hindsight flexibility.

## 1.1 The outward ladder: why these three tests belong together

The framework motivating these tests organizes scale structure into nested context levels. This protocol uses only the outward levels needed to define the three decision objects: a centered present (level 0), a shared-world representation (level +1, anchored at Earth-surface scale), and an outer container layer (level +2, anchored at galaxy scale). A seam is a boundary between adjacent levels where a direct measurement is unavailable and must be mediated through a model or representation. Seam signatures are the operationally detectable consequences of those boundaries: band-limited clustering, pinned-ratio closeness, or activation-scale improvement relative to a null model.

The suite is anchored by a single geometric-mean hinge scale:

UGM := √(ℓ_P · D_obs)

where ℓ_P is the Planck length and D_obs is the declared outer-boundary token (see Section 5.1 for the Outer-Boundary Read rule that determines whether D_obs enters as a diameter or radius). UGM functions as a hinge pixel: the outward ladder radiates from it. The geometric mean is the natural construction when the scales being bridged differ by many orders of magnitude: it is the unique midpoint in logarithmic space, symmetric under exchange of inner and outer anchors. An arithmetic mean of ℓ_P and D_obs would collapse to D_obs; a harmonic mean would collapse to ℓ_P. Because the two anchors differ by roughly 61 orders of magnitude, only the geometric mean provides a balanced midpoint not dominated by either extreme.

One outward step from UGM yields two decision objects at Earth-surface scale. First, √(R_⊕ · UGM) = L_CNS,max defines the upper edge of the BioBand bracket [UGM, L_CNS,max], within which CNS-bearing organism body sizes are predicted to concentrate. Second, a dimensionless ratio χ := R_⊕² / (UGM · R_obs) is compared to the gravitational compactness of the Earth (Φ⊕), yielding the EarthG decision object.

One further outward step yields the T3/T3B decision object: an acceleration scale g_* := c² / D_obs at Milky Way order, which enters as an activation coordinate in galaxy-galaxy weak lensing models. The test asks whether including this coordinate improves plateau fits relative to size-only scaling.

Each step is a computable function of declared tokens — no fitting and no free parameters at the definition stage. Crucially, the three decision objects are not independently chosen targets. They are algebraically coupled: UGM, χ, L_CNS,max, and g_* are all computed from the same five declared tokens (ℓ_P, c, R_obs, D_obs, R_⊕) under typed reads. Closure identities (Section 5.3) make this coupling auditable — if any identity fails, the run is invalid before empirical comparisons begin. This overdetermination is what distinguishes the suite from three unrelated numerical exercises: the tokens that define the BioBand bracket also fix χ and g_*, so the three tests constrain a single mathematical object from different empirical directions.

The outward chain is the simplest complete test of the ladder's first two outward steps. An inward-facing module targeting sub-cellular scale signatures is planned as a separate protocol once its marker set and window definitions are fully frozen.

## 1.2 Scope guardrails and reader contract

To reduce desk-reject risk and to make review criteria unambiguous, we state up front what this paper does and does not claim. Review should focus on operational clarity and enforceability, not on endorsement of a full interpretive framework.

-   Not a results paper: this protocol does not report empirical confirmation. It defines what would count as support or weakening under pre-committed rules.

-   Not numerology: all alignments are evaluated against declared null controls and finite, preregistered swap grids; post hoc narrowing or hidden tuning is disallowed.

-   Not a substitute for field-native standards: each Stage-2 results manuscript will be written in domain-native language and evaluated within its own literature; this protocol exists to make those later papers easier to audit and replicate.

-   Reader promise: reviewers do not need to accept Absolute Relativity as correct; they only need to evaluate whether these AR-derived tests are precisely specified, genuinely falsifiable, and protected against post hoc flexibility.

## 1.3 How to read and review this protocol

This protocol contains three independent modules linked by a single outward ladder model. Reviewers may focus on the module(s) closest to their expertise. Each module specifies a primary dataset (with a preregistered fallback), a primary decision object with thresholds, explicit falsifiers, an invalid-run policy, and a minimum reporting set. The protocol architecture (Sections 4–6) is shared across modules and can be reviewed once.

## 1.4 Contributions and transferability

This protocol makes two linked contributions. First, it preregisters three cross-domain decision objects with explicit refuters and finite sensitivity grids (BioBand, EarthG, T3/T3B). Second, it specifies an audit-grade dissemination architecture based on versioned artifact bundles ('packs') and cryptographic hashes, designed to remain compatible with journal confidentiality policies while still enabling independent verification.

Although the three decision objects in this manuscript are explicitly derived from Absolute Relativity (AR), the protocol architecture is transferable: any project that (i) spans multiple empirical domains, (ii) depends sensitively on conventions/estimators, and (iii) is vulnerable to post hoc 'coherence chasing' can apply the same locking stages, finite swap grids, and control-versus-diagnostic firewall. Transferability here refers to the preregistration machinery, not to the specific constants or targets under test.

AR is used as the worked example because it generates sharply defined, computable targets (pinned tokens and derived constants) once conventions are declared, making it feasible to specify explicit refuters and to separate meaning changes (forks) from preregistered sensitivity checks (swaps). In that sense the protocol is intentionally 'pro-test': it makes the framework's commitments explicit, so that supportive, null, and negative outcomes can be distinguished without moving goalposts.

# 2. Background and suite overview

This section provides only the background needed to understand the three preregistered decision objects and the derived constants that define them. The protocol is intentionally structured so that reviewers can evaluate methodological rigor without endorsing a complete interpretive framework.

## 2.1 Operational glossary

The outward ladder model (Section 1.1) introduces several terms that serve as operational labels in this protocol. Box 2 provides a short glossary. Terms are defined only at the level needed to execute the preregistered procedures.

Box 2. Protocol-relevant glossary of terms.

  ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  Term                                Operational meaning in this protocol
  ----------------------------------- ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  Absolute Relativity (AR)            The theoretical framework that motivates the specific derived constants and decision objects preregistered here. The protocol does not assume AR is correct; it treats AR as a generator of falsifiable targets.

  Context levels (+1, +2, ...)        Shorthand labels used in AR. In this protocol they function only as labels for where a decision object is intended to apply (e.g., '+1 local hinge' vs '+2 activation seam'); no metaphysical claim is required to run the analyses.

  Outward ladder                      The scale-linked adjacency chain UGM → Earth-surface band → Milky Way scale that generates the three decision objects (see Section 1.1).

  FocusShell                          A mandatory declaration that specifies the observational/operational lens for a run (what counts as the '+1 public layer' for that analysis).

  LensPack / Conventions              A mandatory declaration of conventions (e.g., outer-boundary definition, comoving vs proper frame, Earth-radius convention).

  Outer-Boundary Read (OBR)           A typing rule: some derived constants read the outer boundary as a radius (depth read), others as a diameter (span read). The read type is explicit and preregistered.

  Token                               A pinned input quantity (e.g., Planck length, speed of light, Earth radius, outer boundary token) used to compute derived constants.

  Derived constant                    A quantity computed once from pinned tokens and conventions (e.g., UGM, χ) and then treated as fixed for the run.

  Swap vs fork                        A swap is a preregistered sensitivity axis (allowed variation). A fork is a change that alters meaning (e.g., changing the definition of R_obs) and must be reported as a new protocol/version.

  Seam                                A boundary between adjacent context levels where direct measurement is unavailable and must be mediated. In this protocol, seam signatures are the operationally testable consequences of such boundaries (e.g., band-limited clustering, pinned-ratio proximity, activation-scale improvement).

  Closure identity                    An algebraic identity relating derived constants to declared tokens (Section 5.3). Used as an internal consistency audit: failure indicates a convention, unit, or implementation error and invalidates the run, rather than counting as an empirical result.
  ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

Within this protocol, we treat AR's theoretical claims as a generator of a small set of pinned mathematical objects (tokens and derived constants) that can be computed from declared conventions. The Stage-2 papers will test whether those objects exhibit cross-domain coherence. The protocol does not claim that success would establish AR as 'correct' in any global sense; success would instead indicate that the preregistered decision objects show nontrivial alignment under the frozen definitions.

## 2.2 The three-module suite in one paragraph

The suite consists of three modules that test the first two outward steps of the context ladder. All three share the same declared token set and are coupled through closure identities (Section 5.3), so they function as three projections of one pinned mathematical object rather than three independent tests. BioBand tests whether CNS-bearing organism body sizes show a concentration within a bracket [UGM, L_CNS,max] computed from pinned constants — a question addressable in comparative biology. EarthG tests whether a dimensionless ratio χ, constructed from the same tokens, lands in the same scale class as a standard GR compactness measure at Earth — a question addressable from published physical constants alone. T3/T3B tests whether an acceleration coordinate g_*, also derived from the same tokens, improves galaxy-galaxy weak lensing plateau fits when introduced as an activation scale — a question addressable in observational cosmology. Because the tokens are shared, a convention change (e.g., in the outer-boundary definition) propagates to all three modules simultaneously and is auditable.

## 2.3 Why this manuscript is a protocol paper (and why that matters)

Cross-domain programs are especially vulnerable to post hoc flexibility because each domain contains reasonable alternative conventions and estimators. Without preregistration, an investigator can unintentionally (or intentionally) choose the combination of conventions that produces the most favorable alignment. By freezing decision objects and swap grids, this protocol makes convention sensitivity explicit: if a conclusion depends on a particular convention choice, that dependence is reported rather than hidden. Convention sensitivity is not a weakness of the protocol; it is the primary object under test. If an alignment holds only under one convention and breaks under plausible alternatives, that fragility is itself an informative result. This design follows established recommendations in meta-science for reducing questionable research practices and increasing credibility (Kerr, 1998; Simmons et al., 2011; Munafò et al., 2017).

# 3. Overview of the three-module suite

The suite is intentionally structured so that each module can be evaluated in a field-native manner while still sharing a small number of pinned constants and integrity rules. Figure 1 summarizes the suite as three readouts of a shared outward ladder: hinge bracket (BioBand) → hinge fingerprint (EarthG) → activation seam (+2; T3/T3B).

![](figure1.png){width="6.5in"}

*Figure 1. Outward context ladder and the three-module test suite. UGM (hinge pixel, ≈ 0.12 mm) is the geometric mean of the Planck length and the observable-universe diameter. One outward step yields the Earth-surface band, generating the BioBand bracket and the EarthG gravity fingerprint. A second outward step yields the Milky Way activation scale, generating the T3/T3B lensing test. A dashed arrow indicates a planned inward-seam module (sub-cellular scale) as future work.*

## 3.1 Module summary table

Table 1 provides an at-a-glance description of the preregistered decision object, primary data source(s), fallback data source, primary estimator, key preregistered swap axes, and key falsifier for each module. Full details are provided in Section 7 (Module protocols).

  ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  **Module (Claim ID)**    **Pinned decision object**                                                                                        **Primary dataset(s) / Fallback**                                                                                                                                  **Primary estimator & decision rule**                                                                                                                                        **Key preregistered swap axes**                                                                                                 **Key falsifier**
  ------------------------ ----------------------------------------------------------------------------------------------------------------- ------------------------------------------------------------------------------------------------------------------------------------------------------------------ ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------- ------------------------------------------------------------------------------------------------------------------------------- -------------------------------------------------------------------------------------------------------------------------------
  BioBand (CR-PLAN-301)    Enrichment of Tier-A (CNS-bearing) equivalent linear size L_eq within [UGM, L_CNS,max] vs preregistered nulls     Primary: PanTHERIA + AnAge + FishBase + AmphibiaWeb + curated extremes. Fallback: Handbook of Body Masses subset (switch if primary returns <80% expected records)   Enrichment factor + bootstrap CI (B=10,000) + permutation p (P=10,000); robustness across preregistered swaps; FDR across clade strata                                       Outer-boundary fork; Tier-A boundary; size metric (L_eq vs direct length); domesticated/extinct handling; database-source swaps  Effect disappears under mild swaps or appears comparably in null controls / label-shuffled tests

  EarthG (CR-PLAN-302)     δ = log10(χ / Φ⊕) with primary acceptance band |δ| ≤ 0.10 dex (plus preregistered sensitivity bands)             Primary: CODATA 2018 c, ℓ_P; IAU 2015 Earth params; pinned R_obs. Fallback: CODATA 2014 + GRS80 (switch if primary retracted or superseded beyond threshold)       Compute χ and benchmark Φ⊕ across convention swap grid; support requires band satisfaction across all 'mild' swaps (full grid reported)                                      Outer-boundary fork; Earth-radius convention; comparator choice (Φ⊕ primary; {2Φ⊕, Φ⊕/2} sensitivity)                         Proximity holds only after post hoc redefinition or collapses under mild convention swaps

  T3/T3B (CR-PLAN-303)     Model comparison metric + seam-scale stability across swaps                                                       Primary: KiDS DR4.1 SOM-gold shear catalog + lens samples. Fallback: DES Y3 or HSC-Y1 (switch if primary not publicly accessible at Stage-1 freeze)                Mass-bin fits: size-only vs activation model; primary metric ΔAIC and seam-scale stability; support requires preregistered ΔAIC and stability thresholds across mild swaps   Shear calibration; photo-z handling; size definition; stellar-mass proxy; binning; outlier handling; random-subtraction choice   Activation advantage or seam scale is unstable across mild swaps; improvement driven by unpinned systematics choices
  ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

Claim-strength tags used throughout: [DEF] definitions/operational choices; [DER] derived constants computed from pinned tokens; [TEST] empirical checks; [AUD] audit invariants that invalidate a run if violated; [HYP] clearly-labeled exploratory notes.


# 4. Protocol architecture and locking policy

The protocol is organized around (i) explicit locking stages, (ii) versioned artifact bundles (\'packs\') that separate controls from diagnostics, and (iii) a fork discipline that turns convention sensitivity into a reportable object rather than a hidden degree of freedom. This section defines these elements in copy-ready form.

## 4.1 Locking stages: Stage 0, Stage 1, Stage 2

Terminology note: the \'Stage 0/Stage 1/Stage 2\' labels in this manuscript refer to lockpoints in the analysis workflow (protocol-level invariants, per-run freezes, and execution/reporting, respectively). They are not identical to the journal-level Registered Reports Stage 1/Stage 2 terminology, though they serve an analogous purpose of separating design decisions from outcome knowledge.

Stage 0 (this manuscript) locks shared invariants: the core token set, read-typing rule (depth vs span), derived-constant definitions, closure identities and tolerance policy, claim IDs, and the governance rules that distinguish allowed swaps from forks. Stage 1 occurs immediately before each module\'s core run and freezes the program-specific FocusShell/LensPack, Controls Pack, Data Pack, and Run Pack. Stage 2 is the execution phase in which only preregistered swaps within the declared sensitivity grid are permitted; any change of meaning or introduction of new swap axes creates a new fork with new identifiers.

## 4.2 Snapshot-level invariants (Stage 0 rules)

-   FocusShell + LensPack declarations are mandatory for any empirical claim that uses derived constants or makes seam claims. This prevents silent drift in what counts as \'+1\' and what counts as the relevant outer boundary.

-   Outer-Boundary Read (OBR) typing is mandatory: depth reads use R_obs (radius), span reads use D_obs = 2·R_obs (diameter). Diameter is never implicit.

-   Diagnostics firewall: diagnostics (e.g., best-fit parameters, exploratory plots) may be reported but must not influence control choices, thresholds, swap axes, or the primary estimator.

-   Fork discipline: if a change alters meaning (e.g., particle horizon vs Hubble radius; comoving vs proper), it is implemented as an explicit Conventions Pack fork with a new identifier, not as an untracked sensitivity tweak.

-   Closure sheet requirement: each run publishes a one-page closure sheet containing pinned tokens, derived constants, and identity-audit pass/fail checks within a declared tolerance band.

-   Submission-integrity discipline: submission dates, versions, and decision letters are recorded in policy-aware Decision/Revision packs; hash-only entries are permitted where confidentiality requires.

## 4.3 Hash-indexed artifact packs and version discipline

The protocol uses a small taxonomy of artifact bundles (\'packs\') to make later evaluation auditable. Each pack has a defined purpose and allowed contents. Packs are versioned and identified by cryptographic hashes; a human-readable artifacts index maps hashes to their meaning and download locations. This approach supports reproducible computational research (Peng, 2011; Munafò et al., 2017) while remaining compatible with journal policies because sensitive content can be represented by hash-only placeholders when necessary (e.g., confidential correspondence).

Registered Report alignment: for Stage-1 submission, the package will include a completed Center for Open Science Registered Reports checklist as supplementary material, along with an OSF (or equivalent) preregistration link pointing to the frozen Controls Pack and Data Pack hashes.

## 4.4 Pack taxonomy (Table 2)

Table 2 summarizes the minimum packs used in this protocol and the stage at which each is frozen.

  ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  **Pack**                                **Frozen at**                                     **Purpose and required contents**                                                                                                                          **Audit role**
  --------------------------------------- ------------------------------------------------- ---------------------------------------------------------------------------------------------------------------------------------------------------------- ----------------------------------------------------------------------------------------------------------------------
  LensPack / Conventions Pack             Stage 1 (per run); baseline declared at Stage 0   Outer-boundary definition; depth/span read tags; frame conventions (comoving/proper); Earth-radius convention; constants sources                           Defines meaning of tokens and prevents silent convention drift; forks capture alternative meanings

  FocusShell                              Stage 1                                           Declaration of which shell is treated as +1 for the run/stream; any additional role-token mappings required by the module                                 Pins operational layer so derived constants and comparisons are unambiguous

  Controls Pack                           Stage 1                                           Inclusion/exclusion rules; estimator definition; decision thresholds; sensitivity grid (swap axes); multiple-comparison plan; preregistered plots/tables   Prevents outcome-driven switching of estimators or thresholds

  Data Pack                               Stage 1                                           Dataset snapshot identifiers; retrieval scripts; checksums; provenance; exclusion log; preprocessing hashes; license notes                                 Supports exact reconstruction of the analyzed dataset; aligns with FAIR metadata principles (Wilkinson et al., 2016)

  Run Pack                                Stage 1                                           Code version; environment / container spec; random seeds; deterministic replay rules; unit tests; diagnostics firewall compliance checks                   Allows rerun of analysis; documents implementation details

  Results Pack                            Stage 2 output                                    Machine-readable results files; preregistered figures/tables; sensitivity-grid outputs; model-comparison metrics; closure sheet                            Public evidence bundle for Stage-2 manuscripts; supports replication

  Audit Pack (optional but recommended)   Stage 2 or later                                  Independent reruns; reproduction logs; discrepancy notes; third-party checks                                                                               Supports evidence upgrade without changing decision objects

  Submission / Decision Pack              As events occur                                   Submission dates and versions; editorial decisions; revision diffs; policy-aware redactions; hash-only entries where required                              Preserves integrity of the public record without violating confidentiality
  ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

## 4.5 Control-versus-diagnostic firewall

A recurring failure mode in cross-domain work is that diagnostic readouts (e.g., interim best fits, exploratory parameter sweeps) quietly steer control choices. To prevent this, the protocol enforces a control-versus-diagnostic firewall: controls (definitions, inclusion/exclusion rules, estimators, thresholds, and swap axes) must be finalized and hashed before outcome-revealing plots are generated. Diagnostics may be reported, but they cannot determine what counts as the primary test or what counts as success. This firewall is implemented in the pack system by requiring that the Controls Pack be complete and frozen before the Results Pack is produced.

## 4.6 Optional blinding and pre-analysis validation

For programs where blinding is feasible, we recommend a \'hash-before-run\' procedure: code, manifests, and selection cuts are finalized, hashed, and archived before the final analysis is executed. Pre-analysis validation is restricted to non-outcome-revealing checks (schema validation, unit tests, reproducing published sanity checks, verifying catalog sizes) so that errors can be corrected without creating an opportunity for outcome-driven estimator switching.

## 4.7 Module-launch freezes (Stage 1)

Stage 1 is the point at which a module becomes \'launch-locked\'. The Stage-1 freeze is executed immediately before core runs and before any outcome-revealing plots are generated. The goal is to prevent later editing of dataset selection, estimator definitions, thresholds, or swap axes after outcomes are known.

-   Freeze the FocusShell and LensPack/Conventions Pack identifiers for the run (including outer-boundary definition and read typing).

-   Freeze the Controls Pack: inclusion/exclusion rules; estimator definition; decision thresholds; multiple-comparison policy; and the full sensitivity grid (swap axes with mild vs strong labels).

-   Freeze the Data Pack: dataset snapshot identifiers (release, DOI, download timestamp); preprocessing scripts; checksums; and an exclusion log.

-   Freeze the Run Pack: code version hash; environment / container spec; random seeds; deterministic replay rules; and a pre-run audit confirming the diagnostics firewall.

## 4.8 Allowed variation (Stage 2 swap sets)

Stage 2 is the execution and reporting phase. The only allowable changes at Stage 2 are swaps explicitly enumerated in the Stage-1 Controls Pack. Swaps are grouped into a finite sensitivity grid. Each swap axis must specify (i) why the axis exists (a real uncertainty or standard alternative), (ii) the allowed values, and (iii) whether the axis is \'mild\' (expected to preserve meaning) or \'strong\' (meaning-shifting but still predeclared).

-   Primary reporting obligation: report the full swap grid outcomes, not only the baseline run.

-   Mild-swap robustness requirement: a claim is only strengthened when it survives the preregistered mild swaps; sensitivity to strong swaps is reported as a limitation.

-   No new axes rule: adding a swap axis after Stage 1 constitutes a fork and cannot be reported as part of the original claim.

## 4.9 Fork rules and versioning

A fork is required whenever a change alters meaning rather than simply exploring a preregistered sensitivity. Forks are allowed, but they must be explicitly labeled, assigned new identifiers, and reported as separate claims rather than as sensitivity results of the original claim.

-   Meaning changes that require a fork include: changing the definition of R_obs (particle horizon vs Hubble radius), changing frame type (comoving vs proper), changing depth/span typing, or changing what counts as Tier-A in BioBand beyond preregistered boundary handling.

-   Operational upgrades that do not require a fork include: improving documentation, adding an Audit Pack, or running an independent reproduction within the preregistered swap grid.

-   Versioning rule: protocol changes are tracked as versioned documents; Stage-2 manuscripts must cite the exact protocol version and the relevant Claim IDs.

# 5. Core mathematical objects and closure sheet

This section defines the minimal set of tokens and derived constants required by the three modules. All definitions here are treated as Stage-0 invariants for the purposes of this protocol: they are not adjusted to improve empirical agreement. Any alternative convention is implemented as an explicit Conventions Pack fork with a new identifier.

## 5.1 Core tokens and read typing (Outer-Boundary Read rule)

The protocol uses the following core tokens: the Planck length ℓ_P (CODATA; Tiesinga et al., 2021), the speed of light c (CODATA), an Earth scale token R\_⊕ (IAU-recommended radius convention declared in the LensPack; Prša et al., 2016), and an outer boundary token R_obs. Because the outer boundary can enter computations in different structural roles, the protocol requires explicit read typing (the Outer-Boundary Read rule).

-   Depth read: R_obs is treated as a one-sided center-to-boundary quantity. Derived objects that encode a comparison between a local center package and the outer container (e.g., χ in EarthG) are depth-typed.

-   Span read: D_obs = 2·R_obs is treated as a boundary-to-boundary imprint quantity. Derived objects that encode a two-sided activation or seam threshold (e.g., UGM and g\_\*) are span-typed.

-   Same-frame rule: if R_obs depends on cosmological conventions (comoving vs proper, present epoch definition, choice of horizon), those conventions must be declared in the LensPack for that run.

The read-typing requirement serves as the primary anti-rescue discipline in the protocol. Because radius and diameter differ by exactly a factor of two, an untyped protocol could silently switch between them to improve an otherwise failing alignment. By preregistering whether each derived constant uses a depth read or span read, the protocol eliminates this degree of freedom: any post hoc switch in read typing constitutes a fork, not a sensitivity check.

## 5.2 Derived constants (computed once per run and frozen)

Given the pinned tokens, the protocol uses the following derived constants (notation as in the claim registry). Numeric values are not finalized in this manuscript because they depend on the pinned outer-boundary and Earth-radius conventions; instead, the protocol locks the computation rules and the audit identities.

-   UGM (span-typed hinge pixel): UGM := √(ℓ_P · D_obs).

-   χ (depth-typed dimensionless amplitude): χ := R\_⊕² / (UGM · R_obs).

-   BioBand upper bracket: L_CNS,max := √(R\_⊕ · UGM).

-   Optional seam/activation constant for +2 work (span-typed): g\_\* := c² / D_obs. This is treated as an acceleration-scale derived constant; as a point of context, galaxy-scale acceleration regularities such as the radial acceleration relation (McGaugh et al., 2016) motivate treating acceleration scales as empirical objects.

-   Optional hinge-closure time pin (if used): Θ₀ derived from a declared +1 public-span convention; the derivation and convention are pinned in the FocusShell/LensPack.

### 5.2.1 Illustrative baseline values (worked example; non-binding)

To make the definitions concrete, Table 4a provides one illustrative numerical instantiation under a declared baseline convention set. These numbers are not used to tune results; they are included only so reviewers can sanity-check units and magnitudes. Each module's Stage-1 Closure Sheet will recompute these values from its pinned conventions and publish the full audit residuals.

Table 4a. Illustrative baseline values for tokens and derived constants under one declared convention set (for unit/magnitude sanity-checking only).

  --------------------------------------------------------------------------------------------------------------------------------------------------------------------
  Quantity                Definition                                                                                                     Illustrative baseline value
  ----------------------- -------------------------------------------------------------------------------------------------------------- -----------------------------
  ℓ_P                     Planck length (CODATA 2018; Tiesinga et al., 2021)                                                             1.616255×10⁻³⁵ m

  R_obs                   Comoving particle-horizon radius at z=0 under Planck 2018 ΛCDM parameters (≈14.26 Gpc; Aghanim et al., 2020)   4.40×10²⁶ m

  D_obs                   2·R_obs                                                                                                        8.80×10²⁶ m

  UGM                     √(ℓ_P·D_obs)                                                                                                   1.19×10⁻⁴ m (0.119 mm)

  L_CNS,max               √(R\_⊕·UGM), with R\_⊕=6.371×10⁶ m                                                                             27.6 m

  g\_\* (optional)        c²/D_obs                                                                                                       1.02×10⁻¹⁰ m·s⁻²

  χ                       R\_⊕²/(UGM·R_obs)                                                                                              7.73×10⁻¹⁰

  Φ\_⊕                    GM\_⊕/(R\_⊕ c²) (Earth benchmark compactness)                                                                  6.96×10⁻¹⁰

  δ                       log10(χ/Φ\_⊕)                                                                                                  0.045 dex
  --------------------------------------------------------------------------------------------------------------------------------------------------------------------

## 5.3 Implementation-integrity checks (closure identities)

Each run must publish a one-page closure sheet that (i) recomputes derived constants from pinned tokens and conventions and (ii) runs a fixed set of implementation-integrity checks ("closure identities"). These checks function as internal consistency/unit tests: failure indicates an implementation, transcription, or convention error (and invalidates the run), not an empirical failure of a claim. A numerical tolerance policy (significant digits, unit handling, acceptable relative error) is declared at Stage 0 and applied uniformly.

-   Identity 1: D_obs = UGM² / ℓ_P.

-   Identity 2 (if g\_\* used): g\_\* = c² / D_obs.

-   Identity 3 (equivalent): g\_\* = (c² · ℓ_P) / UGM².

-   Any additional project-specific identities used in a module must be listed explicitly in that module\'s Controls Pack.

These identities are not merely unit checks. They express the algebraic coupling between the three modules. Identity 3 shows that g_* (the T3/T3B activation constant) can be re-expressed entirely in terms of UGM (the BioBand hinge scale). Similarly, the definition of χ ties the EarthG decision object to UGM and R_obs. This means the three modules are overdetermined by a shared token set: if a convention error or token mismatch is introduced, the closure identities will detect it before any empirical comparison is attempted. Conversely, if all identities pass, it confirms that the three decision objects are being computed from a single consistent token set — the condition under which the suite functions as a coherent prediction family rather than three independent tests.

## 5.4 Closure sheet requirements

The closure sheet is a one-page table included in the main text (for the baseline run of each module) with the full set of closure sheets provided in supplementary materials. Each closure sheet must include:

-   Pack IDs and hashes for FocusShell, LensPack/Conventions, Controls Pack, Data Pack, Run Pack, and Results Pack.

-   Declared tokens and read tags (depth/span) for R_obs and any other scale tokens.

-   Computed derived constants (UGM, χ, L_CNS,max, and others as applicable).

-   Identity-audit outputs with pass/fail flags and numerical residuals.

-   A diagnostics-leak replay check confirming that no downstream diagnostic influenced controls.

# 6. Claim registry integration

Each preregistered test is assigned a Claim ID that is permanent and version-linked. If a run invalidates a claim, the failure is recorded rather than erased. Claim IDs are not evidence; they are coordination handles. Evidence comes from the Stage-2 results linked to each claim.

## 6.1 Claim-strength tags

Tags mark the epistemic role of each item. They reduce ambiguity about which parts of the protocol are operational definitions, which are derived predictions, which are empirical tests, and which are audit invariants.

-   [DEF]: definitions and operational choices (e.g., Tier-A boundary).
-   [DER]: derived constants computed from pinned tokens (e.g., UGM, χ, g_*).
-   [TEST]: empirical checks subject to preregistered decision rules.
-   [AUD]: audit invariants that invalidate a run if violated (e.g., closure identity failures).
-   [HYP]: clearly-labeled exploratory notes (non-decision-defining).

## 6.2 Claim ID table (Table 3)

Table 3 maps the three preregistered Claim IDs to their decision objects and primary refuters.

  --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  **Claim ID**   **Module**                                                                                                  **Pinned decision object**                                                                                      **Primary refuter / weakening condition**
  -------------- ----------------------------------------------------------------------------------------------------------- --------------------------------------------------------------------------------------------------------------- -------------------------------------------------------------------------------------------------------------------------
  CR-PLAN-301    BioBand                                                                                                     Enrichment of Tier-A (CNS-bearing) body-size density within [UGM, L_CNS,max] vs null controls                   Effect disappears under mild preregistered swaps or appears comparably in null controls / label-shuffled tests

  CR-PLAN-302    EarthG                                                                                                      δ = log10(χ / Φ⊕) within preregistered acceptance band across mild swaps                                        Proximity holds only after post hoc redefinition or collapses under mild convention swaps

  CR-PLAN-303    T3/T3B                                                                                                      ΔAIC_total ≤ −10 on held-out validation dataset, plus seam-parameter stability across mild swaps                ΔAIC_total ≥ 0 on validation, or seam parameters exceed preregistered stability tolerances under mild swaps
  --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

## 6.3 Evidence classes and upgrade path

The protocol supports evidence 'upgrades' without changing decision objects. For example, an initial run may provide a Bronze-level release bundle (Controls/Data/Run/Results packs sufficient for replication), while later runs or third-party replications may provide Silver or Gold upgrades (independent Audit Packs, alternative datasets within the preregistered list, or stronger documentation). Critically, upgrades add evidence without changing the pinned claim definition or the preregistered refuter conditions.


# 7. Module protocols (preregistered analysis plans)

Each module protocol follows a shared template: (i) field-native framing, (ii) pinned decision object, (iii) primary data sources and inclusion/exclusion rules, (iv) primary estimator/model specified in reproducible detail, (v) a finite preregistered sensitivity grid (swap axes) with an explicit \'no new axes after outcomes\' rule, (vi) a decision rule specifying support vs weakening conditions, and (vii) a minimum reporting set and pack list, and (viii) fallback data sources and invalid-run rules.

## 7.1 BioBand (CR-PLAN-301): first outward step — hinge bracket in comparative biology

BioBand tests whether body-size distributions of Tier-A organisms (operationally defined CNS-bearing taxa) exhibit a concentration within a preregistered bracket derived from pinned constants. The prediction logic is straightforward: if UGM defines a minimum grain — the smallest scale at which the shared physical world resolves distinct structure — and if L_CNS,max defines the scale at which an organism's body becomes too large to function as a unified agent within its environment rather than as an environment itself, then organisms requiring centralized neural integration should predominantly fall within the window between these two scales. This is a prediction about where unified agents can exist, not about where organisms in general can exist. The bracket is not calibrated using biological data; it is computed from the closure sheet of the run. BioBand is designed to be evaluated as a comparative-biology test of scale concentration with explicit null controls. Body size and allometric scaling are central themes in macroecology and comparative biology, with broad cross-taxon regularities and ongoing interest in whether constraints generate characteristic scale structure (Brown et al., 2004; Bonner, 2006). BioBand frames the AR-derived bracket as a preregistered candidate window evaluated against large-N trait databases, with explicit null controls and sensitivity swaps.

### 7.1.1 Pinned objects and primary hypothesis

The pinned objects are the hinge pixel UGM and the BioBand upper bracket L_CNS,max, computed as: UGM := √(ℓ_P · D_obs) and L_CNS,max := √(R\_⊕ · UGM). These quantities define the BioBand bracket \[UGM, L_CNS,max\].

Primary hypothesis (TEST): Under a frozen Tier-A definition, representative/extreme body-size distributions of Tier-A organisms show increased density within \[UGM, L_CNS,max\] compared to declared null classes (e.g., taxa without CNS) and compared to randomized controls.

### 7.1.2 Tier-A definition and boundary cases

Tier-A (DEF, primary) is defined operationally as taxa exhibiting a centralized nervous system (CNS) with a discrete central processing structure (brain or cerebral ganglia) and longitudinal nerve cords, supporting integrated, actively motile behaviour. Implementation is by a preregistered taxonomy mapping (Stage-1 Controls Pack) that assigns each record to Tier-A, Tier-A′ (boundary), or Tier-0 (CNS-absent) based on NCBI taxonomy identifiers and an explicit inclusion/exclusion list.

-   Primary Tier-A inclusions (examples; exact list frozen in Controls Pack): Vertebrata; Arthropoda; Mollusca (including Cephalopoda); Annelida.

-   Primary Tier-0 exclusions: non-metazoans (plants/fungi/protists) and metazoan lineages without a nervous system (e.g., Porifera; Placozoa).

-   Tier-A′ boundary (sensitivity category): lineages with diffuse or non-centralized nervous systems (e.g., Cnidaria and Ctenophora nerve nets; echinoderm nerve rings). These are excluded from the primary Tier-A analysis but included in a preregistered sensitivity run.

-   Ambiguous cases: if nervous-system centralization cannot be classified from the preregistered mapping, the record is excluded (with counts reported) rather than decided ad hoc.

### 7.1.3 Size metric policy and standardization

Because the BioBand bracket \[UGM, L_CNS,max\] is a length-scale bracket, the primary size proxy is preregistered as log10(L_eq / m), where L_eq is an equivalent linear size computed from adult body mass M using a pinned reference density ρ_ref = 1000 kg·m⁻³ (water density): L_eq := (M/ρ_ref)\^{1/3}. This provides a single cross-taxon length proxy from widely available mass data without clade-specific allometric tuning. When a database provides a direct linear measure (e.g., maximum total length), that measure is used only as a preregistered swap axis and is reported as a sensitivity check.

### 7.1.4 Data sources and provenance

BioBand uses large-N trait and life-history databases supplemented by curated lists for extreme sizes. Suggested starting sources include PanTHERIA for mammals (Jones et al., 2009), the AnAge database (Tacutu et al., 2013), FishBase (Froese and Pauly, eds.), and AmphibiaWeb. The Stage-1 Data Pack for BioBand freezes: (i) the exact snapshot/release identifiers or download dates, (ii) any selection cuts (e.g., extant vs extinct, domesticated species handling), and (iii) preprocessing scripts and checksums. As a scoping indication for feasibility, PanTHERIA provides species-level coverage across the full mammal class (\~5,000+ species), and FishBase currently covers \>36,000 fish species; after Tier-A mapping and data-quality filtering, the Tier-A sample size is expected to be on the order of 10\^4--10\^5 records. The exact N is pinned and reported at Stage-1 freeze and is not used to revise decision thresholds.

### 7.1.5 Primary estimator, null controls, and multiple comparisons

Primary estimator (global stratum): Let B := \[UGM, L_CNS,max\] be the preregistered BioBand bracket in meters. Let {L_i} be the Tier-A size proxy in meters (primary: L_eq). The observed bracket occupancy is p_obs := (1/N) · Σ\_{i=1..N} 𝟙(L_i ∈ B).

Random-bracket null (primary): define the bracket log-width w := log10(L_CNS,max/UGM). Sample K = 10,000 brackets {B_k} of the same width by drawing the lower bound uniformly in log10-space over a preregistered size range \[L_min, L_max\] = \[10⁻⁹ m, 10² m\], i.e., log10(L_low,k) \~ Uniform(log10(L_min), log10(L_max) − w), and B_k := \[L_low,k, 10\^w·L_low,k\]. Compute p_k for each bracket. The one-sided p-value is p_rb := (1 + #{k : p_k ≥ p_obs})/(K + 1). Define enrichment E_rb := p_obs / mean_k(p_k).

Label-shuffle null (diagnostic specificity check): within a preregistered reference set (Tier-A ∪ Tier-0, restricted to records with the same size proxy available), permute Tier labels P = 10,000 times, recompute p_obs\^π on the permuted Tier-A set, and compute p_lab := (1 + #{π : p_obs\^π ≥ p_obs})/(P + 1).

Uncertainty: bootstrap B = 10,000 resamples of the Tier-A set with replacement; report 2.5--97.5% percentile confidence intervals for p_obs and E_rb. All strata-specific runs (if any) reuse the same estimator and K/P/B values. If clade-stratified analyses are reported (secondary), p_rb values across strata are controlled at FDR q = 0.05 using Benjamini--Hochberg (Benjamini and Hochberg, 1995).

Pre-registered null controls include:

-   Taxa without CNS (plants/fungi; CNS-absent lineages) analyzed under the same size-metric and database pipeline.

-   Random bracket baselines drawn from a broad log-size grid, preserving the bracket width but randomizing its location to estimate chance enrichment.

-   Label-shuffle tests in which CNS labels are permuted among taxa to estimate false enrichment under the observed size distribution.

### 7.1.6 Sensitivity grid and decision rule

The BioBand sensitivity grid (Stage-1 Controls Pack) is a finite set of preregistered swap axes: (i) Tier-A boundary-case handling (Tier-A vs Tier-A′ inclusion), (ii) size proxy (primary L_eq vs direct length where available), (iii) inclusion/exclusion of domesticated and recently extinct taxa, and (iv) database-source swaps when multiple sources provide the same trait. Outer-boundary convention changes are treated as Conventions Pack forks (not swaps) and are reported as separate runs.

-   Primary decision rule (baseline conventions, primary Tier-A and L_eq): Support requires (a) p_rb ≤ 0.01 and E_rb ≥ 1.25, and (b) label-shuffle p_lab ≤ 0.05.

-   Robustness requirement: under every preregistered \'mild\' swap, the effect must remain directionally consistent with p_rb ≤ 0.05 and E_rb ≥ 1.10 (all swap outcomes reported).

-   Specificity check: the same bracket evaluated on Tier-0 records (when an appropriate Tier-0 comparator set exists in the frozen dataset) must not show comparable enrichment (p_rb,0 ≥ 0.10).

-   Weakening is concluded if the baseline run fails p_rb ≤ 0.10 or E_rb ≈ 1, or if bracket enrichment appears equally (or more strongly) in Tier-0 or in label-shuffle controls.

Sample size and sensitivity: after Stage-1 data freeze, the protocol reports N (Tier-A count) and the effective log-width w of the bracket. A preregistered Monte Carlo sensitivity analysis (10,000 simulations under the random-bracket null at the observed N) will estimate the minimum enrichment E_rb detectable with 80% probability at α=0.01. This sensitivity report is descriptive and does not alter thresholds or swap axes.

### 7.1.7 Minimum reporting set and Stage-2 pathway

-   Distribution plot(s) of log body size for Tier-A taxa and null controls with bracket overlay.

-   Enrichment table reporting observed vs expected occupancy and uncertainty (bootstrap/permutation).

-   Sensitivity-grid heatmap (or equivalent) showing robustness of enrichment across swap axes.

-   Release bundle: closure sheet + Controls/Data/Run/Results packs sufficient for replication.

Stage-2 manuscript target: a comparative-biology results paper written in field-native terms (body-size distributions and trait extremes) that cites this protocol and the BioBand Claim ID.

### 7.1.8 Fallback data source and invalid-run rules

Fallback: if the primary combination (PanTHERIA + AnAge + FishBase + AmphibiaWeb + curated extremes) returns fewer than 80% of expected species records at Stage-1 freeze, the module falls back to the Handbook of Body Masses subset. The switch trigger is evaluated before any outcome-revealing analysis. If both primary and fallback fail, the module is paused and reported as infeasible while the other modules proceed.

Invalid-run rules: a run is declared invalid if (i) fewer than 500 species pass QC filters across all Tier-A clades, (ii) the enrichment test returns NaN or a degenerate permutation distribution (fewer than 100 unique permutation values), or (iii) the closure-sheet identity check fails (Section 5.3). Invalid runs are documented but not used in decision rules.


## 7.2 EarthG (CR-PLAN-302): first outward step — local hinge fingerprint in gravity

EarthG tests whether a dimensionless ratio χ, computed from pinned constants and a pinned outer-boundary token, is proximate to a canonical dimensionless Earth benchmark from general relativity. The prediction logic is: if the hinge scale and outer-boundary read discipline are physically meaningful, they should leave a detectable fingerprint in local gravitational quantities at the Earth anchor. Specifically, χ is constructed entirely from geometric scales (Earth radius, hinge scale, outer boundary) without using mass or Newton's gravitational constant G. If χ nevertheless lands in the same dimensionless band as the standard GR surface potential Φ⊕ — which is defined using G and M⊕ — that proximity is non-trivial and convention-auditable. This is a convention-explicit computation with a preregistered swap grid; it is designed to be falsifiable by mild convention changes. Dimensionless ratios linking local gravitational quantities to wider scale parameters have a long history in theoretical physics and cosmology (e.g., 'large-number' relations; Dirac, 1937, 1938). EarthG treats any proximity as an auditable computation rather than a narrative: constants, conventions, and swap axes are pinned before calculation and reported as a full grid.

### 7.2.1 Pinned objects and comparator policy

χ is defined as χ := R\_⊕² / (UGM · R_obs) and is depth-typed under the Outer-Boundary Read rule. The primary general-relativistic benchmark comparator is the Earth\'s surface compactness/potential Φ\_⊕ := GM\_⊕/(R\_⊕ c²) (equivalently g\_⊕ R\_⊕/c²). To transparently handle common factor-of-two conventions in the literature, the protocol preregisters a finite comparator set, but treats Φ\_⊕ as primary and reports {2Φ\_⊕, Φ\_⊕/2} only as sensitivity checks (not as alternate primary targets).

### 7.2.2 Constants and convention sources

Constants are taken from authoritative sources: CODATA recommended values for c and ℓ_P, and IAU-recommended Earth parameters for GM\_⊕ and Earth radius conventions (mean vs equatorial; Prša et al., 2016). The LensPack pins which radius convention is used. The Conventions Pack pins the definition of R_obs (baseline and forks) and any cosmological frame conventions.

### 7.2.3 Decision object, tolerance band, and swap grid

The EarthG decision object is δ := log10(χ / Φ\_⊕), where χ := R\_⊕²/(UGM·R_obs) and Φ\_⊕ := GM\_⊕/(R\_⊕ c²). Primary tolerance band: support requires \|δ\| ≤ 0.10 dex under the baseline convention set and across all preregistered \'mild\' swaps. Sensitivity bands (reported but not decision-defining): \|δ\| ≤ 0.05 dex and \|δ\| ≤ 0.20 dex. The swap grid includes: (i) Earth-radius convention, and (ii) comparator choice as a sensitivity axis (primary Φ\_⊕; secondary {2Φ\_⊕, Φ\_⊕/2}). Outer-boundary definition changes are Conventions Pack forks and are reported as separate runs. The protocol requires reporting the full grid as a table rather than a single tuned number.

### 7.2.4 Minimum reporting set and Stage-2 pathway

-   Closure sheet showing pinned constants and audit identities.

-   Table reporting χ, Φ\_⊕, δ, and the full swap grid outcomes.

-   Short narrative note describing the convention choices and whether proximity is robust or convention-sensitive.

Stage-2 manuscript target: a short convention-explicit methods note or brief communication reporting the computed grid and audit artifacts.

### 7.2.5 Fallback data source and invalid-run rules

Fallback: primary constant sources are CODATA 2018 (c, ℓ_P), IAU 2015 (R_⊕, GM_⊕), and the declared R_obs convention. If any primary source is retracted or superseded by a value differing by more than 3σ from the current value before Stage-1 freeze, the module falls back to CODATA 2014 + GRS80 Earth reference ellipsoid. Because EarthG uses only published physical constants, data-access failure is extremely unlikely; the primary risk is convention revision, handled by the swap grid.

Invalid-run rules: a run is declared invalid if (i) any input token is undefined or returns a non-numeric value, or (ii) the closure-sheet identity check fails. EarthG is computationally minimal (a single formula evaluation across a swap grid); invalid runs would indicate a coding error rather than a data problem.

### 7.2.6 Prior public record

A preliminary numerical evaluation of the χ–Φ⊕ proximity was submitted to Research Notes of the AAS (submission AAS72252; December 2025) as a mechanism-free observation note reporting only the geometric proximity and a sensitivity table. The note was declined on editorial scope grounds: RNAAS does not publish works of novel theory, and the note was judged to lack sufficient theoretical scaffolding to motivate reader interest without one (Nimmo, 2025b). This outcome illustrates why the present protocol approach is necessary: a standalone numerical proximity, however convention-auditable, requires a preregistered testing framework to be scientifically evaluable. The reproduction script (calc_proximity.py) and the full submission/decision record are publicly archived on Zenodo (Nimmo, 2025b; DOI: 10.5281/zenodo.17940462). The Zenodo deposit uses CODATA 2022 constants and a 47 Gly particle-horizon baseline; the protocol's illustrative worked example (Table 4a) uses the Planck 2018 ΛCDM-derived horizon (~14.26 Gpc ≈ 46.5 Gly). Both fall within the preregistered swap grid, and the δ values (~0.04–0.05 dex) are well within the primary acceptance band (|δ| ≤ 0.10 dex). This prior record establishes that the EarthG computation existed and was submitted before this protocol manuscript, providing independent timeline evidence for the preregistration claim.


## 7.3 T3/T3B (CR-PLAN-303): second outward step — activation seam in galaxy-galaxy weak lensing

T3/T3B tests for evidence of a size-dependent seam activation in galaxy-galaxy lensing that is consistent with a preregistered activation coordinate anchored to Milky-Way scale. The primary goal is not to discover a best-fit seam scale post hoc; it is to evaluate whether an activation model improves predictive fit over a null model and whether the inferred seam scale is stable under preregistered systematic swaps. The prediction logic extends the outward ladder one step beyond the Earth anchor: if the hinge and outer-boundary structure continue outward, the next seam should appear at galaxy scale. Specifically, the acceleration scale g_* := c²/D_obs is derived from the same outer-boundary token that anchors UGM, and it falls in the regime of known galaxy-scale acceleration regularities (~10⁻¹⁰ m s⁻²). The test asks whether this specific, preregistered scale improves model fits — not whether some activation scale exists. Galaxy--galaxy lensing provides an independent gravitational probe complementary to rotation-curve based scaling relations, and empirical regularities such as the radial acceleration relation motivate targeted tests for structured, size-dependent deviations from simple scaling (McGaugh et al., 2016). This module operationalizes one such test with a preregistered anchor, cross-dataset validation, and a fixed swap grid.

### 7.3.1 Data sources and Stage-1 freeze

Primary datasets (Stage-1 freeze): the protocol uses the publicly released KiDS weak-lensing source catalog KiDS DR4.1 SOM-gold together with two preregistered lens samples built from KiDS photometry products: (i) a KiDS-only lens table (KiDSonly) and (ii) a lens table derived from the KiDS-ESO-DR5 multiband catalog via a frozen VO query (DR5only). Both datasets use the same source-shear catalog and the same prestacking code path so that differences can be audited as lens-sample differences rather than pipeline drift. Key survey documentation for the source and photometry products will be cited in the Data Pack (e.g., Kuijken et al., 2019; Giblin et al., 2021; Wright et al., 2020; Wright et al., 2024).

Binning (frozen in Stage-1 Controls Pack): stellar-mass bins log10(M\*/M⊙) = \[10.2,10.5), \[10.5,10.8), \[10.8,11.1\]; size bins R_G (kpc) = \[1.5,3.0), \[3.0,5.0), \[5.0,8.0), \[8.0,12.0\]; angular separation bins (arcsec) = {10, 15, 22, 32, 46, 66, 95, 137, 198, 285, 410, 592, 855, 1236, 1787, 2583}. Any record-level cuts (e.g., minimum lens--source redshift separation, quality flags) are pinned in the Data Pack before analysis.

Variables (preregistered definitions): R_G is the physical galaxy size in kpc (primary: r-band half-light radius converted to kpc at the lens redshift; alternatives only as preregistered swap axes). M\_\* is the stellar mass proxy (primary: log10(M\*/M⊙) from the KiDS public stellar-mass product; alternatives only as preregistered swap axes).

Activation coordinate: define a Milky-Way--anchored seam scale function R_MW(M\_\*) := R_seam · (M\_\*/M_ref)\^η, where M_ref is a fixed Milky Way reference stellar mass (pinned in Controls Pack) and (R_seam, η) are global seam parameters. The activation coordinate is x := R_G / R_MW(M\_\*). For each (mass bin, size bin) stack j, define the activation fraction f_MW,j := mean_i 𝟙(x_i ≥ 1) over lenses i in that stack.

Pipeline and estimator (preregistered): (i) prestack tangential-shear profiles γ_t(θ) for each (mass bin, size bin) lens stack using the frozen source and lens catalogs, including a preregistered random-lens subtraction; (ii) extract a plateau amplitude A_θ per stack using a preregistered plateau finder over θ ∈ \[10, 3000\] arcsec with strict-gate parameters (plateau_slope_abs_max = 1×10⁻⁵, min_bins = 5), and bootstrap_n = 2000 (seed = 42) to obtain uncertainty estimates; (iii) mark stacks as claimable only if the plateau finder identifies at least one qualifying plateau window and the bootstrap CI is finite. Only claimable stacks enter confirmatory model comparison.

Models: within each stellar-mass bin m, the null (size-only) model is A_θ = a_m + b_m R_G + ε. The activation model is A_θ = a_m + b_m R_G + d_m f_MW + ε, where f_MW is the preregistered activation fraction computed from x := R_G/R_MW(M\_\*) (Section 7.3.2). Fits use a Gaussian likelihood with per-stack σ_j taken from the bootstrap CI (converted to an SE in a preregistered way).

The T3/T3B swap grid includes major known systematics: shear calibration choice (baseline: survey-team recommended multiplicative calibration; alternatives preregistered), photometric-redshift handling (baseline: SOM-gold; alternatives preregistered), size definition, stellar-mass proxy choice, binning scheme, and outlier handling. Each axis includes a \'reason to exist\' (uncertainty scope) and a \'kill switch\' specifying when the axis should be retired (e.g., if later guidance from the survey team indicates an option is invalid). All fits are run across the full swap grid; the protocol forbids selecting a single \'best\' run as the conclusion.

Cross-dataset validation (primary): KiDSonly is used as the training dataset to select seam parameters (R_seam, η) on the preregistered grid (Section 7.3.2) by minimizing AIC_activation. Those seam parameters are then held fixed and evaluated on DR5only (validation) with no re-optimization. Decision rule: support requires ΔAIC_total ≤ −10 (a common \'strong support\' heuristic for AIC differences; Burnham and Anderson, 2004) on the validation dataset and seam-parameter stability across mild swaps (\|ΔR_seam\| ≤ 1.0 kpc and \|Δη\| ≤ 0.10). Weakening is concluded if ΔAIC_total ≥ 0 on validation or if seam estimates vary beyond tolerance under mild swaps.

Sensitivity analyses (pre-registered): (i) reverse the training/validation roles (DR5only → KiDSonly) as a robustness check; (ii) report per-mass-bin ΔAIC_m values (secondary; not decision-defining); (iii) parametric bootstrap under the null model (10,000 simulations) to estimate the expected ΔAIC_total distribution under no activation. These sensitivity analyses do not change the primary thresholds.

### 7.3.2 Variables and activation coordinate

Definitions and data objects for T3/T3B are specified in Section 7.3.1. This subsection pins the activation-coordinate functional form and the finite seam-parameter grid used for cross-dataset training/validation. The Milky-Way anchor function is R_MW(M\_\*) := R_seam · (M\_\*/M_ref)\^η, where M_ref is fixed to 6×10\^10 M⊙ (Milky Way stellar mass; Licquia & Newman, 2015) and (R_seam, η) are global seam parameters. The preregistered grid is R_seam ∈ {2.0, 2.5, ..., 12.0} kpc (step 0.5 kpc) and η ∈ {−0.25, −0.20, ..., +0.25} (step 0.05). Grid search is performed on the training dataset only (KiDSonly) by minimizing AIC_activation as defined in Section 7.3.1. Tie-break rule: if multiple grid points are within ΔAIC_activation ≤ 2 of the minimum, select the median (R_seam, η) among the tied set. The selected parameters are then held fixed for validation (DR5only) and for all preregistered mild swaps.

### 7.3.3 Model family, estimator, and decision rule

Within each mass bin, the protocol compares a null model (no activation term; size-only scaling) to an activation model that includes the preregistered x-dependent term. Primary model comparison is quantified using ΔAIC (Akaike, 1974; Burnham and Anderson, 2004) computed under the frozen likelihood, binning, and covariance-handling choices in Section 7.3.1. Secondary diagnostics (reported but not decision-defining) may include ΔBIC (Schwarz, 1978) and an approximate Bayes-factor interpretation (Kass and Raftery, 1995) for readers who prefer those summaries. The primary decision object for CR-PLAN-303 is ΔAIC_total on the held-out validation dataset together with seam-parameter stability under the preregistered mild-swap grid (stability tolerances are specified in Section 7.3.1).

### 7.3.4 Systematics swap grid and kill switches

The T3/T3B systematics swap grid is finite and preregistered (Section 7.3.1 and the Stage-1 Controls Pack) and includes the major known weak-lensing systematics and analysis choices (e.g., shear calibration options, photometric-redshift handling, size definition, stellar-mass proxy choice, binning scheme, and outlier handling). Each swap axis must include a \'reason to exist\' (documented uncertainty scope) and a \'kill switch\' specifying when the axis is invalidated (e.g., if later survey-team guidance indicates an option is obsolete). All fits are executed across the full swap grid; the protocol forbids selecting a single favorable run as the conclusion.

### 7.3.5 Minimum reporting set and Stage-2 pathway

-   Primary lensing observable plots with model overlays for both null and activation models (preregistered plot set).

-   Model-comparison table across mass bins and across swap grid axes.

-   Seam-scale/activation-threshold stability plots and sensitivity-grid summary.

-   Release bundle: full Data/Run/Results packs and reproduction guide sufficient for independent rerun.

Stage-2 manuscript target: a weak-lensing methods/results paper written in survey-native language, with explicit disclosure of swap-grid sensitivity.

Foundational methods references include Bartelmann and Schneider (2001) for weak gravitational lensing and Mandelbaum et al. (2006) for early galaxy-galaxy lensing baselines; survey-specific references are pinned in the Data Pack for the chosen catalog.

### 7.3.6 Fallback data source and invalid-run rules

Fallback: if the KiDS DR4.1 SOM-gold shear catalog is not publicly accessible at Stage-1 freeze, or if the available survey area falls below the minimum needed for the preregistered binning scheme, the module falls back to DES Y3 shape catalogs or HSC-Y1 shear catalogs (in that priority order). The switch trigger is evaluated before any outcome-revealing analysis. The activation coordinate g_* and model family are defined identically regardless of survey; only survey-specific calibration columns change.

Invalid-run rules: a run is declared invalid if (i) the shear catalog contains fewer than the preregistered minimum source count per mass bin, (ii) the model fitting procedure fails to converge for more than 20% of bins, (iii) the ΔAIC distribution is dominated by a single bin (leave-one-bin-out check), or (iv) the closure-sheet identity check fails. Invalid runs are documented and reported but do not enter the primary decision rule.

# 8. Data, code, and materials availability plan

The protocol is designed to comply with open-science norms while respecting upstream data licenses and journal confidentiality policies. All primary datasets used by the three modules are public, but some may have redistribution restrictions; in such cases the Data Pack provides retrieval scripts and checksums rather than mirroring restricted files.

-   Protocol archive: the protocol text, templates, and claim registry excerpt will be archived as a DOI-minted snapshot (e.g., OSF or Zenodo) with a hash-indexed artifacts index.

-   Open templates and code: closure-sheet generator and analysis skeletons released under an OSI-approved license; versioned releases are cited by DOI where possible.

-   Per-module repositories: each module maintains its own Data Pack and Run Pack consistent with upstream licenses; where mirroring is not allowed, provide retrieval scripts and checksums.

-   Artifacts index: a human-readable mapping from hashes to artifact meaning and download locations; hash-only entries are used where confidentiality or licensing requires redaction.

-   FAIR alignment: machine-readable manifest metadata (dataset identifiers, versions, checksums, processing steps) are included in each Data Pack in line with FAIR principles (Wilkinson et al., 2016).

Data availability statement: No data are associated with this article.

Software and code: Analyses will be implemented in Python (≥3.10) using NumPy, SciPy, Astropy, and standard scientific libraries. Exact package versions will be pinned in the Stage-1 Run Pack for each module. All analysis code will be released under an open-source license (MIT or BSD-3-Clause) alongside the Stage-2 Results Pack. An open-source alternative is available for every tool used. A reproduction script for the EarthG baseline computation (calc_proximity.py) is publicly archived on Zenodo (Nimmo, 2025b; DOI: 10.5281/zenodo.17940462).

# 9. Dissemination and Stage-2 results pathway

This protocol is designed to generate three independent, domain-facing Stage-2 manuscripts. Each Stage-2 paper cites this protocol and the relevant Claim ID, and it links to the corresponding Results Pack and closure sheet. This structure allows each domain community to evaluate evidence using familiar standards while maintaining cross-module audit coherence.

-   BioBand Stage-2: comparative biology / macroecology results paper (body-size distributions and trait extremes) with preregistered enrichment statistic and full sensitivity grid.

-   EarthG Stage-2: short convention-explicit computation note reporting χ and the benchmark comparator across the preregistered grid. A preliminary version of this computation was submitted to RNAAS (AAS72252; December 2025) and declined for editorial scope reasons (see Section 7.2.6); the Stage-2 note will cite this protocol as the theoretical scaffolding the standalone note lacked.

-   T3/T3B Stage-2: galaxy-galaxy weak-lensing methods/results paper reporting activation-model comparison and seam-scale stability across preregistered systematics swaps.

Negative-results policy: null or negative outcomes will be released with the same disclosure level and artifact chain as positive outcomes. The protocol treats negative results as informative constraints rather than as failures to be hidden.

Submission integrity: submission dates, versions, and editorial outcomes are recorded in Decision/Revision packs. Where confidentiality policies require, the pack may contain hash-only placeholders for correspondence while still preserving an auditable timeline and version history.

Optional third-party audits: external replicators may contribute Audit Packs documenting independent reruns or alternative analyses within the preregistered swap grid. Audit Packs are treated as evidence upgrades that do not alter decision objects.

A companion protocol covering an inward-facing module (targeting sub-cellular scale signatures at the −1/−2 seam) is planned as a separate publication once its marker set and window definitions are fully frozen. That protocol will reference the present outward suite as prior art.

# 10. Limitations, risk controls, and ethics/disclosures

This manuscript is intentionally limited in scope. It does not establish the correctness of AR or any other global theory. It establishes how evidence will be generated and evaluated under preregistered rules so that later results can be interpreted without hindsight flexibility.

## 10.1 Key limitations

-   Outward ladder only: this protocol covers only the first two outward steps of the context ladder. An inward-facing module is deferred to a separate protocol because it requires additional theoretical grounding and a systematic marker-set definition that is not yet frozen.

-   Cross-domain coherence is not equivalent to mechanism: even if decision objects align, follow-up work is required to rule out alternative explanations and to connect results to accepted mechanisms in each field.

-   Convention sensitivity may be real: if a conclusion depends on a particular outer-boundary or radius convention, that dependence must be reported and treated as a limitation, not hidden by selecting a favorable convention.

-   Observational pipelines inherit upstream uncertainties: especially in weak lensing, results depend on survey calibrations and systematic corrections; the protocol mitigates this via preregistered swap grids but cannot eliminate upstream uncertainty.

## 10.2 Risk controls (pre-empting common reviewer concerns)

-   Anti-numerology control: the protocol enforces preregistered null models, explicit swap grids, and fork discipline; no post hoc narrowing of brackets or windows is allowed. Additionally, because the three decision objects are algebraically coupled through shared tokens and closure identities (Section 5.3), they cannot be independently tuned. A convention choice that improves one module's alignment may worsen another's. This coupling elevates the suite above isolated numerical coincidences: it is a single prediction family evaluated from three empirical directions.

-   Anti-overclaiming control: Stage-2 papers are written in domain-native language with conservative interpretation; no claim of 'replacement theory' is made on the basis of a single module.

-   Provenance infrastructure is not evidence: hashes/identifiers function only to preserve the research record; scientific claims stand on public data and preregistered analysis.

## 10.3 Feasibility and data-access risk controls

Data access is verified prior to execution for each module, but no outcome-revealing analysis is performed before the confirmatory run. Each module follows a fallback ladder:

1.  Primary dataset (specified in Section 7 and Table 1).
2.  Preregistered fallback dataset (specified in Sections 7.1.8, 7.2.5, 7.3.6 and Table 1).
3.  If both primary and fallback are inaccessible or fail QC: the module is paused and reported as infeasible while the remaining modules proceed. The pause is documented publicly.

Compute requirements are modest: BioBand and EarthG are executable on a standard laptop; T3/T3B may require moderate cluster time for the full shear catalog depending on binning scheme.

## 10.4 Ethics, consent, and competing interests

No new human or animal data are collected for this protocol paper. All analyses use published datasets and literature-reported measurements. Any potential conflicts of interest are disclosed in the Declarations section.

# 11. Supplementary materials (recommended bundle)

To keep the main text readable while preserving auditability, this protocol is designed to be accompanied by a compact supplementary bundle. The bundle is structured as versioned packs with a hash-indexed artifacts map.

-   Full claim registry excerpt (including [DEF], [DER], [TEST], and [AUD] entries for CR-PLAN-301..303).

-   Pack templates: FocusShell template; LensPack/Conventions template; Controls Pack template; Data Pack template; Run Pack template; Results Pack template; Decision/Revision template.

-   Closure-sheet template plus a script/notebook that generates the closure sheet from pinned tokens and conventions (Appendix A provides the field layout).

-   A minimal worked example (dummy values or a prior public run) showing the exact structure of a release bundle and the sensitivity-grid reporting format. For EarthG, the Zenodo-archived reproduction script and RNAAS submission record (Nimmo, 2025b) serve as a public worked example of the computation format.

-   Artifacts index (hash map) listing pack identifiers, hashes, and download locations (with hash-only placeholders where needed).

-   Completed Registered Reports Stage-1 alignment checklist (mapping COS/Chambers-style criteria to specific manuscript sections).

-   Execution plan worksheet (data acquisition method, QC gates, compute requirements, and expected artifacts per module).

# 12. Declarations

Funding: No external funding was received for the preparation of this protocol manuscript.

Competing interests: The author is affiliated with the Absolute Relativity Project. No other competing interests are declared.

Author contributions: Single-author manuscript. The author conceived the protocol structure, wrote the manuscript, and designed the preregistration and audit architecture.

Ethics approval and consent to participate: Not applicable (no new human or animal subjects research).

Data and code availability: See Section 8. All code, manifests, and permitted data snapshots will be archived in a DOI-minting repository with cryptographic hashes. A reproduction script for the EarthG computation is already publicly archived (Nimmo, 2025b; DOI: 10.5281/zenodo.17940462).

Generative AI disclosure: Generative AI tools (Claude, Anthropic) were used to assist with manuscript drafting, structural editing, and reference formatting. All scientific content, analytical decisions, and protocol specifications were conceived and verified by the author. AI-generated text was reviewed, edited, and approved by the author before inclusion.


# References

Akaike, H. (1974). A new look at the statistical model identification. IEEE Transactions on Automatic Control, 19(6), 716-723. https://doi.org/10.1109/TAC.1974.1100705.

Bartelmann, M., & Schneider, P. (2001). Weak gravitational lensing. Physics Reports, 340, 291-472. (Also available as arXiv:astro-ph/9912508).

Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society: Series B (Methodological), 57(1), 289-300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x.

Bonner, J.T. (2006). Why Size Matters: From Bacteria to Blue Whales. Princeton University Press. https://doi.org/10.1515/9781400837557.

Brown, J.H., Gillooly, J.F., Allen, A.P., Savage, V.M., & West, G.B. (2004). Toward a metabolic theory of ecology. Ecology, 85(7), 1771--1789. https://doi.org/10.1890/03-9000.

Burnham, K. P., & Anderson, D. R. (2004). Multimodel inference: understanding AIC and BIC in model selection. Sociological Methods & Research, 33(2), 261--304. https://doi.org/10.1177/0049124104268644.

Center for Open Science. (n.d.). Registered Reports. https://www.cos.io/initiatives/registered-reports (accessed 7 February 2026).

Chambers, C.D. (2013). Registered reports: a new publishing initiative at Cortex. Cortex, 49(3), 609-610. https://doi.org/10.1016/j.cortex.2012.12.016.

Dirac, P.A.M. (1937). The cosmological constants. Nature, 139, 323. https://doi.org/10.1038/139323a0.

Dirac, P.A.M. (1938). A new basis for cosmology. Proceedings of the Royal Society A, 165, 199--208. https://doi.org/10.1098/rspa.1938.0053.

Froese, R., & Pauly, D. (eds.). (2025). FishBase. World Wide Web electronic publication. www.fishbase.org, version (11/2025) (accessed 7 February 2026).

Giblin, B., Heymans, C., Asgari, M., Hildebrandt, H., Hoekstra, H., Joachimi, B., Kannawadi, A., Kuijken, K., Lin, C.-A., Miller, L., Tröster, T., van den Busch, J.L., Wright, A.H., Bilicki, M., Blake, C., Dvornik, A., Erben, T., Getman, F., Glazebrook, K., Joudaki, S., Shan, H., Valentijn, E.A., & Wolf, C. (2021). KiDS-1000 catalogue: weak gravitational lensing shear measurements. Astronomy & Astrophysics, 645, A105. https://doi.org/10.1051/0004-6361/202038058.

Jones, K.E., Bielby, J., Cardillo, M., Fritz, S.A., O\'Dell, J., Orme, C.D.L., Safi, K., Sechrest, W., Boakes, E.H., Carbone, C., Connolly, C., Cutts, M.J., Foster, J.K., Grenyer, R., Habib, M., Plaster, C.A., Price, S.A., Rigby, E.A., Rist, J., Teacher, A., Bininda-Emonds, O.R.P., Gittleman, J.L., Mace, G.M., & Purvis, A. (2009). PanTHERIA: a species-level database of life history, ecology, and geography of extant and recently extinct mammals. Ecology, 90(9), 2648. https://doi.org/10.1890/08-1494.1.

Kass, R.E., & Raftery, A.E. (1995). Bayes factors. Journal of the American Statistical Association, 90(430), 773-795. https://doi.org/10.1080/01621459.1995.10476572.

Kerr, N.L. (1998). HARKing: Hypothesizing after the results are known. Personality and Social Psychology Review, 2(3), 196-217. https://doi.org/10.1207/s15327957pspr0203_4.

Kuijken, K., Heymans, C., Hildebrandt, H., Erben, T., de Jong, J.T.A., Verdoes Kleijn, G., Nakajima, R., McFarland, J., Radovich, M., Valentijn, E.A., Begeman, K.G., Bilicki, M., Blake, C., Dvornik, A., Getman, F., Grado, A., Napolitano, N.R., Capaccioli, M., & Schneider, P. (2019). The fourth data release of the Kilo-Degree Survey: ugri imaging and nine-band optical--infrared photometry over 1000 square degrees. Astronomy & Astrophysics, 625, A2. https://doi.org/10.1051/0004-6361/201834918.

Licquia, T.C., & Newman, J.A. (2015). Improved estimates of the Milky Way's stellar mass and star formation rate from hierarchical Bayesian meta-analysis. The Astrophysical Journal, 806(1), 96. https://doi.org/10.1088/0004-637X/806/1/96.

Mandelbaum, R., Seljak, U., Kauffmann, G., Hirata, C.M., & Brinkmann, J. (2006). Galaxy halo masses and satellite fractions from galaxy-galaxy lensing in the SDSS. Monthly Notices of the Royal Astronomical Society, 368, 715-731. https://doi.org/10.1111/j.1365-2966.2006.10156.x.

McGaugh, S.S., Lelli, F., & Schombert, J.M. (2016). The Radial Acceleration Relation in Rotationally Supported Galaxies. Physical Review Letters, 117, 201101. https://doi.org/10.1103/PhysRevLett.117.201101.

Munafò, M.R., Nosek, B.A., Bishop, D.V.M., Button, K.S., Chambers, C.D., Percie du Sert, N., Simonsohn, U., Wagenmakers, E.-J., Ware, J.J., & Ioannidis, J.P.A. (2017). A manifesto for reproducible science. Nature Human Behaviour, 1, 0021. https://doi.org/10.1038/s41562-016-0021.

Nimmo, K. (2025b). Reproduction script and submission record for: A numerical proximity between Earth's dimensionless surface potential and a Planck–horizon scale ratio [Software and data]. Zenodo. https://doi.org/10.5281/zenodo.17940462.

Nosek, B.A., & Lakens, D. (2014). Registered reports: a method to increase the credibility of published results. Social Psychology, 45(3), 137-141. https://doi.org/10.1027/1864-9335/a000192.

Peng, R.D. (2011). Reproducible Research in Computational Science. Science, 334(6060), 1226-1227. https://doi.org/10.1126/science.1213847.

Planck Collaboration (Aghanim, N., et al.). (2020). Planck 2018 results. VI. Cosmological parameters. Astronomy & Astrophysics, 641, A6. https://doi.org/10.1051/0004-6361/201833910.

Prša, A., Harmanec, P., Torres, G., Mamajek, E.E., Asplund, M., Capitaine, N., Christensen-Dalsgaard, J., Depagne, É., Haberreiter, M., Hekker, S., Hilton, J.L., Kopp, G., Kostov, V., Kurtz, D.W., Laskar, J., Mason, B.D., Milone, E.F., Montgomery, M.M., Richards, M.T., Schmutz, W., Schou, J., & Stewart, S.G. (2016). Nominal values for selected solar and planetary quantities: IAU 2015 Resolution B3. The Astronomical Journal, 152(2), 41. https://doi.org/10.3847/0004-6256/152/2/41.

Schwarz, G. (1978). Estimating the dimension of a model. The Annals of Statistics, 6(2), 461-464. https://doi.org/10.1214/aos/1176344136.

Simmons, J.P., Nelson, L.D., & Simonsohn, U. (2011). False-Positive Psychology: Undisclosed Flexibility in Data Collection and Analysis Allows Presenting Anything as Significant. Psychological Science. https://doi.org/10.1177/0956797611417632.

Tacutu, R., Craig, T., Budovsky, A., Wuttke, D., Lehmann, G., Taranukha, D., Costa, J., Fraifeld, V.E., & de Magalhães, J.P. (2013). Human Ageing Genomic Resources: integrated databases and tools for the biology and genetics of ageing. Nucleic Acids Research, 41(D1), D1027--D1033. https://doi.org/10.1093/nar/gks1155.

Tiesinga, E., Mohr, P. J., Newell, D. B., & Taylor, B. N. (2021). CODATA recommended values of the fundamental physical constants: 2018. Reviews of Modern Physics, 93, 025010. https://doi.org/10.1103/RevModPhys.93.025010.

Wilkinson, M.D., Dumontier, M., Aalbersberg, I.J.J., Appleton, G., Axton, M., Baak, A., Blomberg, N., Boiten, J.-W., da Silva Santos, L.B., Bourne, P.E., Bouwman, J., Brookes, A.J., Clark, T., Crosas, M., Dillo, I., Dumon, O., Edmunds, S., Evelo, C.T., Finkers, R., Gonzalez-Beltran, A., Gray, A.J.G., Groth, P., Goble, C., Grethe, J.S., Heringa, J., 't Hoen, P.A.C., Hooft, R., Kuhn, T., Kok, R., Kok, J., Lusher, S.J., Martone, M.E., Mons, A., Packer, A.L., Persson, B., Rocca-Serra, P., Roos, M., van Schaik, R., Sansone, S.-A., Schultes, E., Sengstag, T., Slater, T., Strawn, G., Swertz, M.A., Thompson, M., van der Lei, J., van Mulligen, E., Velterop, J., Waagmeester, A., Wittenburg, P., Wolstencroft, K., Zhao, J., & Mons, B. (2016). The FAIR Guiding Principles for scientific data management and stewardship. Scientific Data, 3, 160018. https://doi.org/10.1038/sdata.2016.18.

Wright, A.H., Hildebrandt, H., van den Busch, J.L., Heymans, C., Joachimi, B., Kannawadi, A., & Kuijken, K. (2020). KiDS-1000 catalogue: Redshift distributions and their calibration. Astronomy & Astrophysics, 640, L14. https://doi.org/10.1051/0004-6361/202038389.

Wright, A.H., Kuijken, K., Hildebrandt, H., Erben, T., Heymans, C., Nakajima, R., Schneider, P., & Valentijn, E.A. (2024). The KiDS-ESO-DR5 multi-band source catalogue. Astronomy & Astrophysics, 686, A170. https://doi.org/10.1051/0004-6361/202347337.

# Appendix A. Closure sheet template (field layout)

This appendix provides a field-level template for the one-page closure sheet described in Section 5.4. Values are populated per module run and included in the Results Pack; the template itself is part of the Stage-0 pack templates bundle. Additional closure checks must be preregistered in the Stage-1 Controls Pack.

  ----------------------------------------------------------------------------------------------------------------------------------------------------
  **Protocol version**                   \[e.g., v0.5; DOI/archival link if available\]
  -------------------------------------- -------------------------------------------------------------------------------------------------------------
  **Claim ID / Module**                 \[CR-PLAN-30x; BioBand/EarthG/T3/T3B\]

  **Stage-1 freeze timestamp**           \[ISO timestamp; hash of Controls/Data/Run pack manifests\]

  **FocusShell ID (hash)**               \[\...\]

  **LensPack / Conventions ID (hash)**   \[\...\]

  **Controls Pack ID (hash)**            \[\...\]

  **Data Pack ID (hash)**                \[\...\]

  **Run Pack ID (hash)**                 \[\...\]

  **Results Pack ID (hash)**             \[\...\]

  **Pinned tokens**                      c, ℓ_P, R\_⊕, R_obs (with units; source; depth/span tag for R_obs)

  **Derived constants**                  UGM; χ; L_CNS,max; g\_\*; other module-specific derived constants

  **Identity audits**                    Identity 1 residual + pass/fail; Identity 2 residual + pass/fail (if used); Identity 3 residual + pass/fail

  **Diagnostics firewall check**         Replay check pass/fail (confirm diagnostics did not affect controls)

  **Declared swap grid**                 List of swap axes and values (mild vs strong labels); confirmation that full grid is reported

  **Notes / deviations**                 Preregistered deviations only (if any).
  ----------------------------------------------------------------------------------------------------------------------------------------------------

# Appendix B. Execution plan worksheet

For each module, this appendix summarizes the practical steps required to move from Stage-0 (this protocol) to Stage-1 (frozen run) to Stage-2 (results).

**BioBand (CR-PLAN-301)**

-   Data acquisition: download PanTHERIA body-mass table (Ecological Archives); download AnAge longevity database; download FishBase/AmphibiaWeb species lists via API; manually curate extreme-size species from primary literature.
-   QC gates: species deduplication; body-mass-to-length conversion validation; Tier-A classification verification; minimum species count check (≥500 Tier-A species).
-   Compute: laptop-scale (minutes). Single-threaded Python script.
-   Expected artifacts: Data Pack (species table + metadata); Run Pack (script + environment + logs); Results Pack (enrichment statistics + sensitivity grid + figures).

**EarthG (CR-PLAN-302)**

-   Data acquisition: retrieve CODATA recommended values (NIST website); retrieve IAU nominal Earth parameters; declare R_obs convention.
-   QC gates: cross-check constant values against at least two independent sources; verify unit consistency; closure-sheet identity check.
-   Compute: trivial (seconds). Single formula evaluation across swap grid.
-   Expected artifacts: Data Pack (constant table + sources); Run Pack (script + grid output); Results Pack (δ values across swap grid + figures).

**T3/T3B (CR-PLAN-303)**

-   Data acquisition: download KiDS DR4.1 SOM-gold shear catalog from ESO archive; download photometric redshift and stellar-mass catalogs from KiDS data release page.
-   QC gates: verify catalog completeness against published source counts; apply preregistered selection cuts; verify shear calibration columns present; minimum source count per mass bin.
-   Compute: moderate (hours to days depending on binning). May require cluster access for full catalog processing; model fitting is parallelizable.
-   Expected artifacts: Data Pack (catalog subset + selection logs); Run Pack (fitting code + environment + convergence logs); Results Pack (ΔAIC table + seam-parameter estimates + sensitivity grid + figures).

