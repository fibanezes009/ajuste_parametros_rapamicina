# Parameter Plausibility Audit

## Model Diagnostics
- structure: two_stage_glycerol_feed_uptake_growth_product
- score: 0.0585098
- rmse_X: 0.308305
- rmse_S: 0.990391
- rmse_P: 57.5889
- feed_total_ml: 1001.31
- glycerol_added_g: 100.131
- glycerol_max_g_l: 23.1713
- glycerol_final_g_l: 2.54967e-16
- glycerol_mass_max_g: 69.3965
- product_max_mg_l: 1334.02
- product_final_mg_l: 1266.3
- product_mass_max_mg: 4002.06
- biomass_max_g_l: 10.0856
- biomass_final_g_l: 9.248
- biomass_mass_final_g: 27.744
- do_min_mg_l: 2.4
- do_max_mg_l: 2.4
- volume_final_ml: 3000

## DO Interpretation
- The fitted model uses `oxygen_kind='controlled'`, so DO is an imposed setpoint, not a prediction.
- The imposed controlled DO setpoint is 30% of saturation: 2.4 mg/L when `O_sat = 8 mg/L`.
- Because no DO measurements are available, KLa/OUR parameters are not identifiable from X/S/P alone.
- This is defensible only if the experiment maintained about 30% DO; otherwise use the measured setpoint or remove DO from the plotted predictive variables.

## Glycerol Interpretation
- The model does not generate glycerol; it accumulates because the inferred feed adds concentrated glycerol faster than cells consume it.
- Current feed adds about 100 g glycerol total and predicts a maximum residual glycerol around 23 g/L.
- Without measured glycerol or true feed records, this is weakly identifiable. Treat residual glycerol as a hypothesis, not a validated state.

## Literature Anchors Checked
- Yen and Hsiao, 2013, Journal of Bioscience and Bioengineering: Effects of dissolved oxygen level on rapamycin production by pellet-form of Streptomyces hygroscopicus. Confirms DO level matters for rapamycin, so an arbitrary DO trajectory should not be over-interpreted.
- Kojima, Cheng, Mohan and Demain, 1995, Journal of Industrial Microbiology: Carbon source nutrition of rapamycin biosynthesis in Streptomyces hygroscopicus. Confirms carbon source choice is a known determinant of rapamycin biosynthesis.
- Chen et al., 1999/2008, Process Biochemistry: rapamycin process-control and fed-batch/DCO2 work. Confirms fed-batch/process-control context exists for rapamycin fermentation, but our feed profile still needs operation data or glycerol measurements.

## Parameter Flags
| Parameter | Value | Status | Note |
|---|---:|---|---|
| qS_max | 0.0705062 | plausible | Specific glucose uptake around 0.07 g/g/h is slow but reasonable for a secondary-metabolite phase. |
| Yxs | 0.19803 | plausible-low | 0.20 gX/gS is lower than purely growth-oriented cultures but plausible when substrate supports maintenance/product formation. |
| Ks | 7.12522 | plausible | 7 g/L is high-affinity-poor Monod behavior; acceptable as an empirical glucose depletion shape. |
| Xmax | 40.3172 | weakly identifiable | Fitted carrying capacity is much higher than observed X, so it acts mostly as a nonbinding cap. |
| F_low | 19.9996 | check operation | mL/h feed rate; plausible only if feed was truly near 20 mL/h from 50 h. |
| F_high | 24.1308 | check operation | mL/h feed rate; pushes final volume to Vmax, so it is operation-identifiability sensitive. |
| mumaxG | 0.017018 | plausible | 0.017 h^-1 is slow glycerol-supported growth, consistent with production phase rather than rapid growth. |
| qG_max | 0.0467845 | plausible | 0.047 g glycerol/gX/h is moderate. |
| KG | 0.155263 | suspicious-low | Very low KG makes glycerol uptake almost saturated whenever glycerol is present; likely compensating for no glycerol measurements. |
| Yps_G | 0.105952 | suspicious-low | Near lower bound; model says glycerol mostly supports growth/energy, not direct product yield. |
| alpha | 110.829 | empirical | Large growth-associated product coefficient; units depend on model form and should not be interpreted as a pure yield. |
| beta | 4.84875 | plausible-empirical | Non-growth-associated production term is moderate in this empirical scaling. |
| kdP | 0.0399999 | suspicious-high | Near upper bound; half-life about 17 h, likely compensates for product decline after 144 h. |
| K_low | 10 | at-bound | Near upper bound; low-substrate activation is broad and may be structurally too flexible. |
| kd_X | 0.00659426 | plausible | 0.0066 h^-1 is a reasonable slow decay/maintenance loss. |
| ms | 0.000328787 | plausible-low | Low maintenance term after separating qS from growth. |
| Yps_G_bound_flag | 0.105952 | at lower bound | Direct product-from-glycerol yield is not supported by available X/S/P data. |
| kdP_bound_flag | 0.0399999 | near upper bound | Product degradation is probably absorbing the late product drop. |
| K_low_bound_flag | 10 | at upper bound | Refit with wider/product alternative or fix activation from process knowledge. |
