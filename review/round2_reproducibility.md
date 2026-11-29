# Round 2 numeric reproducibility review

Open major issues: 0

I reread the compiled abstract and Results on main PDF pages 1 and 6–8. Main PDF SHA-256 was `2574dac2179398acd515e0b7984c7b1c3a2c636ea95bb68eec31182d3e96e95f`. The revised supplement, SHA-256 `95670bcc748bb9035dbc85bd254477c399780cf8af585810f2be8eaa3eb33743`, contains the corresponding donor, target, and interval definitions.

- **R1 cleared.** The Results and the supplement use percentage points for signed ERR contrasts. The rendered sign and both endpoints match the registry.
- **R2 cleared.** The Results identify the score-level ERR donor and recipient counts and give the one-percent convention. They state that the sensitivity estimates retain the recipient cohort, show the two sensitivity intervals, and point to Table 2 for the primary intervals.

Every displayed study number matched its registered display, in order, with 18 occurrences in the abstract and 96 in Results. The 93 distinct keys were traced across 13 input, configuration, and analysis-output sources and their scripts. Regenerating the registry from the study tables reproduced all 61,101 values, source assignments, and formatted values. It preserved the 61,080 pre-review values and added descriptive counts, cohort years, and frozen scoring diagnostics. Independent end-to-end recomputation in a clean checkout remains the P13 check.
