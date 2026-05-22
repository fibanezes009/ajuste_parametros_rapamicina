# Auditoría de plausibilidad de parámetros

## Diagnósticos del modelo
- estructura: two_stage_glycerol_feed_uptake_growth_product
- score: 0.0573661
- rmse_X: 0.396854
- rmse_S: 1.04647
- rmse_P: 44.1617
- alimentación_total_ml: 999.523
- glicerol_agregado_g: 99.9523
- glicerol_máximo_g_l: 13.7783
- glicerol_final_g_l: 0.978889
- masa_máxima_glicerol_g: 40.6267
- producto_máximo_mg_l: 1320.22
- producto_final_mg_l: 1260.35
- masa_máxima_producto_mg: 3960.65
- biomasa_máxima_g_l: 9.94237
- biomasa_final_g_l: 9.32147
- masa_final_biomasa_g: 27.9644
- do_mínimo_mg_l: 2.4
- do_máximo_mg_l: 2.4
- volumen_final_ml: 3000

## Interpretación del oxígeno disuelto
- El modelo ajustado usa `oxygen_kind='controlled'`, por lo que el DO es un setpoint impuesto y no una predicción independiente.
- El setpoint de DO controlado equivale a 30% de saturación: 2.4 mg/L cuando `O_sat = 8 mg/L`.
- Como no hay mediciones de DO, parámetros de transferencia/consumo de oxígeno como KLa u OUR no son identificables usando solo X/S/P.
- Esta representación es defendible solo si el experimento mantuvo aproximadamente 30% de DO; si no, debe usarse el setpoint medido o retirar el DO de las variables predictivas graficadas.

## Interpretación del glicerol
- El modelo no genera glicerol; lo acumula porque la alimentación inferida agrega glicerol concentrado más rápido de lo que las células lo consumen.
- La alimentación actual agrega 100 g de glicerol total y predice un glicerol residual máximo cercano a 13.8 g/L.
- Sin mediciones de glicerol ni registros reales de alimentación, este estado es débilmente identificable. Debe tratarse como una hipótesis, no como un estado validado.

## Cotas usadas en este reajuste
- `Ks` para la captación del sustrato/glucosa medido se restringió a 0.1-1.0 g/L, consistente con el rango fisiológico conservador solicitado para un modelo de fuente de carbono de alta afinidad.
- Las cotas de crecimiento, rendimiento y decaimiento se estrecharon hacia valores aparentes típicos de fermentaciones aerobias lentas de metabolito secundario, en vez de usar rangos numéricos demasiado amplios.
- Los parámetros de glicerol y las tasas de alimentación siguen siendo parámetros operacionales/efectivos porque no se midieron glicerol residual ni trayectoria real de alimentación.
- El volumen final del reactor se impone como restricción operacional: `V_final = 3000 mL`.

## Anclas bibliográficas revisadas
- Yen y Hsiao, 2013, Journal of Bioscience and Bioengineering: efectos del nivel de oxígeno disuelto sobre la producción de rapamicina por pellets de `Streptomyces hygroscopicus`. Confirma que el DO importa para la rapamicina, por lo que una trayectoria arbitraria de DO no debe sobreinterpretarse.
- Kojima, Cheng, Mohan y Demain, 1995, Journal of Industrial Microbiology: nutrición por fuente de carbono en la biosíntesis de rapamicina en `Streptomyces hygroscopicus`. Confirma que la fuente de carbono es un determinante conocido de la biosíntesis de rapamicina.
- Chen et al., 1999/2008, Process Biochemistry: trabajos de control de proceso, fed-batch y DCO2 en rapamicina. Confirma que el contexto fed-batch/control de proceso es relevante, aunque este perfil de alimentación todavía requiere datos operacionales o mediciones de glicerol.

## Señales por parámetro
| Parámetro | Valor | Estado | Nota |
|---|---:|---|---|
| qS_max | 0.0543021 | plausible | Dentro de cotas conservadoras de captación para una fase lenta de metabolito secundario. |
| Yxs | 0.341317 | plausible | Dentro de un rango conservador de rendimiento de biomasa; sigue siendo un rendimiento aparente porque producto y mantenimiento están agrupados. |
| Ks | 0.100056 | restringido por literatura/en cota inferior | Restringido a 0.1-1.0 g/L para evitar el valor previo no físico de baja afinidad aparente. El óptimo actual queda en el borde inferior, por lo que conviene fijar Ks o perfilarlo en ajustes futuros. |
| Xmax | 24.9947 | débilmente identificable/alto | La capacidad de carga queda por encima de la biomasa observada y cerca de su cota superior conservadora; debe interpretarse como una cota numérica, no como máximo medido. |
| F_low | 0.00705012 | revisar operación | La alimentación de primera etapa es muy baja; la mayor parte del aumento de volumen se desplaza a la etapa de alimentación alta para satisfacer el volumen final. |
| F_high | 17.3462 | revisar operación | La alimentación de segunda etapa lleva el reactor a 3000 mL; debe contrastarse con el registro real de alimentación. |
| mumaxG | 0.0599432 | cerca de cota superior | El crecimiento soportado por glicerol alcanza la cota superior conservadora, lo que sugiere que crecimiento, alimentación y glicerol siguen correlacionados. |
| qG_max | 0.101756 | plausible-alto | La captación específica de glicerol está dentro del rango restringido, pero en la zona alta. |
| KG | 8.28316 | plausible-efectivo | Dentro del rango restringido de afinidad por glicerol; sigue siendo débilmente identificable sin mediciones de glicerol. |
| Yps_G | 6.3812 | plausible-efectivo | Ya no queda forzado a la cota inferior, pero sigue siendo una contribución aparente producto/glicerol. |
| alpha | 121.287 | empírico | Coeficiente de producto asociado a crecimiento; sus unidades dependen de la forma del modelo y no debe interpretarse como rendimiento termodinámico puro. |
| beta | 0.0115059 | cerca de cota inferior | La producción no asociada a crecimiento queda casi inactiva; la formación de producto queda explicada principalmente por términos de crecimiento/glicerol. |
| kdP | 0.0108572 | plausible-efectivo | Dentro del rango restringido de degradación; todavía puede absorber la caída tardía de producto. |
| K_low | 0.05 | en cota inferior | La activación por bajo sustrato queda muy abrupta bajo la nueva cota; la estructura de activación de producto sigue siendo incierta. |
| kd_X | 0.0118111 | cerca de cota superior | La compensación por decaimiento/dilución celular queda cerca de la cota superior conservadora. |
| ms | 0.000891769 | plausible-bajo | El mantenimiento sigue siendo bajo después de separar captación de sustrato y crecimiento. |
| alerta_cota_Ks | 0.100056 | en cota restringida | Ks está restringido por literatura, pero sigue sin identificarse independientemente usando solo X/S/P. |
| alerta_cota_Xmax | 24.9947 | cerca de cota superior | El parámetro de capacidad de carga sigue débilmente identificado. |
| alerta_cota_mumaxG | 0.0599432 | cerca de cota superior | El crecimiento soportado por glicerol está compensando dinámicas no medidas de alimentación/glicerol. |
| alerta_cota_K_low | 0.05 | en cota restringida | La activación por bajo sustrato debería fijarse desde conocimiento de proceso o probarse con una estructura alternativa de producto. |
| alerta_cota_kd_X | 0.0118111 | cerca de cota superior | El decaimiento celular no debe sobreinterpretarse sin datos de viabilidad o incertidumbre de peso seco. |
