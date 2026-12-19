Helios | Four-candidate browser regression
All identifiers, numbers and responses are invented for software testing.
Source reviewed: QuasparHealthLab-Cell PR 30, commit bfc4d8b32c99758c8adb3baa9ad652cb71a7301a.

Setup
Use a clean checkout, install requirements-workspace.txt, and start the local workspace.
Open /vaccine-cases. Create a case with patient AUDIT1 and specimen S1.
Select the practice option. Use a fresh work directory for each independent run.
Upload candidates.csv as the candidate table. The order to record is A, B, C, D.
The budget is three. Always verify the displayed result AND downloaded JSON.

What happened at the reviewed commit
1. The page accepted four rows but still asked for the candidate table. No ranking field appeared.
2. Uploading paired-before-freeze.json showed the outcome for D. The page then allowed a ranking to be recorded and frozen. The export said the ranking preceded any outcome import.
3. With A, B, C, D recorded and frozen, outcomes-partial.csv moved D into the reported top three and credited it as a success. The export also showed B, C, D.
4. After a complete upload, the unknown-ID file produced five measurements for four candidates. A conflicting repeat for B changed a miss into a hit.

Checks to run after the fix
The candidate table alone should enable recording. Freeze A, B, C, D before loading an outcome file. Use one outcomes file per clean run.
- outcomes-partial.csv: first three A, B, C. A is unknown. B and C are negative. The result is indeterminate. D is the first observed positive at original rank 4.
- outcomes-complete.csv: first three A, B, C. All three are negative. Coverage is no. D is positive at rank 4.
- outcomes-hit.csv: first three A, B, C. A is positive. Coverage is yes.
- outcomes-unknown-id.csv: reject the unregistered ID X without changing the saved result.
- outcomes-conflict.csv: reject the conflicting calls for B without changing the saved result.

Additional checks
Try uploading paired-before-freeze.json before recording in a separate fresh case. The system must prevent advance exposure in a blinded run or explicitly mark the run retrospective.
Re-import identical data and check that the record is stable. An attempted replacement must preserve the original result and its audit history.
Restart the app, reopen the case, and compare the stored ordering, missing measurements, result and downloaded report with the originals.
