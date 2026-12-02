# One specimen or one session?

A simulated optical instrument must distinguish material B2 from A. Each session tests two B2 preparations under partly shared conditions. Calling either preparation A makes that session fail. Use the counts below to decide what you would tell a researcher asking how often the instrument gets B2 wrong.

| Pooled two-band replay | Count |
| --- | ---: |
| Sessions | 768 |
| B2 preparations | 1,536 |
| Preparations called A | 438 |
| Sessions with at least one B2 called A | 297 |

## Which number belongs in the report?

A colleague writes, “The instrument misclassified 42.16% of B2 specimens.” Write one sentence for a researcher testing a single specimen and another for a researcher running two preparations per session.

<details>
<summary>Compare your sentences with the replay</summary>

Across specimens, 438/1,536 = **28.52%** were called A. Across sessions, 297/768 = **38.67%** had at least one false call. The two-sided 95% Wilson interval for the session probability was 35.29–42.16%. The 42.16% figure is the upper endpoint for sessions. A specimen-level uncertainty estimate also needs to account for shared sessions.

</details>

## Do two preparations behave like independent tries?

Use the single-preparation rate to predict the chance of at least one false call in two independent tries with the same error probability. Compare your prediction with the observed session rate. Then work out how many sessions had zero, one, or two false calls.

<details>
<summary>Check the independence prediction and account for every call</summary>

The independence prediction is 1 − (1 − 438/1,536)² = **48.90%**. The observed rate is 38.67%. Errors occurred together more often than the independence calculation predicts.

Assign one false call to each of the 297 affected sessions. The remaining 438 − 297 = **141** must be second false calls. That leaves **156** sessions with exactly one and **471** with zero. Check both totals: 471 + 156 + 141 = 768 sessions, and 156 + 2 × 141 = 438 false calls.

</details>

## What would you do in a new lab?

You can spend your next acquisition time on repeat scans of one preparation or on fresh preparations across several sessions. Which design would help you estimate how the instrument transfers to a new preparation batch?

<details>
<summary>Discuss the experimental choice</summary>

Prepare fresh specimens across sessions and keep the session and preparation identifiers. Repeat scans within a preparation help estimate readout repeatability. Fresh preparations and sessions let you test whether the classification rule transfers across batches. For paired comparisons across acquisition policies, keep each session together when resampling.

These counts came from a simulation with zero modeled gain drift and preparation SD 0.015. They show the consequence of shared variation within this simulation. A physical error rate requires measurements.

</details>

MPIT Research · Synthetic direct-transmission pilot · Primary seed 967702 · Pooled bookends, 50/50 split  
[Verified replay](https://github.com/khmccall04-dot/mpit-research/actions/runs/46802983956) · [Study design](https://github.com/khmccall04-dot/mpit-research/blob/0965766fba12547f327610da5b0e01130fa58b65/research/timed_transmission/BOOKENDS.md)
