// Portada del informe final (no cuenta para el límite de 10 páginas)
#set page(numbering: none)

// Encabezado institucional con el logo

// Título al centro de la página
#place(
  horizon + center,
)[
  #set align(center)
  #block(width: 90%)[
    #text(size: 22pt, weight: "semibold")[Corrección de atenuación en SPECT a partir de rayos X: extrapolación logarítmica versus conversión bilineal del coeficiente de atenuación]
  ]
  #v(0.8cm)
  #text(size: 14pt)[Informe final del proyecto]
]

// Enlaces al código (abajo a la izquierda)
#place(
  bottom + left,
)[
  #set text(size: 10pt)
  *Repositorio (entrega-final):* \
  #link("https://github.com/spennerhag/IBM2101_SPECT/tree/main")[`https://github.com/spennerhag/IBM2101_SPECT/tree/main`] \
  #v(0.2cm)

]

// Integrantes, equipo docente y fecha (abajo a la derecha, sobre los enlaces)
#place(
  bottom + right,
  dy: -2.6cm,
)[
  #set align(right)
  #set text(size: 13pt)
  Martín Arenas \
  Sofía Flores \
  Sebastián Pennerhag \
  Sebastián Vargas \
  #v(0.3cm)
  #set text(size: 11pt)
  Profesor: Carlos A. Sing Long \
  Ayudante: Gabriel Vásquez \
  Diciembre de 2026
]

#pagebreak()
#counter(page).update(1)
