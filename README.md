# Protocol2023

Análisis reproducible del experimento de novedad contextual, memoria visual (Figura Compleja de Rey) y pensamiento divergente (AUT) con EEG humano.

## Estado

Este repositorio inicia una versión limpia para los análisis finales de la tesis doctoral y el artículo. El procesamiento histórico está conservado en [Protocol2023-legacy](https://github.com/pedrobenedetti/Protocol2023-legacy) y el desarrollo anterior de extracción de features EEG en [EEG-FeatExt](https://github.com/pedrobenedetti/EEG-FeatExt). Los scripts se incorporarán aquí cuando se revisen y validen para el análisis final.

## Definiciones de trabajo

- REY: puntaje en el test dividido por el puntaje obtenido durante el entrenamiento (`Puntaje / Train`). Los cálculos conservan la precisión completa.
- AUT: fluencia + flexibilidad + originalidad objetiva (`AUTo`) o subjetiva (`AUTs`). El criterio principal entre ambas correcciones está pendiente.
- EEG: reposo (40), evocación de REY (60) y AUT (100). Las exclusiones por calidad EEG se documentan por separado de las exclusiones conductuales.
- La unidad de inferencia y validación predictiva es el participante. PCA y elastic net son análisis exploratorios hasta completar la revisión del pipeline y sus resultados.

## Datos

No incorporar a este repositorio público grabaciones EEG, planillas con nombres ni datos individuales identificables. Los datos de entrada y las salidas locales quedan fuera del control de versiones mediante `.gitignore`.
