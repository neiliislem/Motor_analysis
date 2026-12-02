from filtres import (
    plot_bode,
    design_rif_kaiser,
    design_rii_butterworth,
)

# 1. Tracer les 3 bandes (BF, MF, HF) d'une méthode
plot_bode("butterworth")
plot_bode("kaiser")
