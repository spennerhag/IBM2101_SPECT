
#include "portada_y_logo/content/portada_proyecto.typ"

// Tabla de contenidos (no cuenta para el límite de 10 páginas)
#[
  #set page(numbering: none)
  #outline(title: "Índice", depth: 2, indent: auto)
  #pagebreak()
]
#counter(page).update(1)

= Resumen
En SPECT, los fotones se atenúan dentro del paciente, lo que subestima la actividad. La corrección clínica usa un mapa de atenuación $mu$ obtenido de una CT, cuyas unidades Hounsfield deben trasladarse desde ≈70 keV a la energía de emisión. En este trabajo se implementaron y compararon tres conversiones (escalamiento simple, bilineal y extrapolación logarítmica) y la corrección uniforme de Chang, integradas en una reconstrucción OSEM a 208 keV, el fotopico de $""^(177)"Lu"$. Se evaluaron contra coeficientes del NIST, en un fantoma digital con actividad conocida y en 8 estudios SPECT/CT de 2 pacientes tratados con $""^(177)"Lu"$-DOTATATE, donde además se desalineó la CT. Sin corrección, la actividad se subestima en torno a 75 %, y Chang deja errores de hasta 20 %. La conversión bilineal fue la más robusta: deja la lesión ósea del fantoma a −1,7 % de la reconstrucción con el $mu$ real, frente a +8,9 % del escalamiento simple. En los pacientes, las tres conversiones difieren menos de 2 % del mapa del fabricante, mientras que desalinear la CT 10 a 15 mm cambia la actividad hasta 16 %, por lo que el registro entre CT y SPECT es la principal fuente de error.

= 1. Introducción y problema motivador

En gammagrafía y SPECT el fotón gamma se emite dentro del paciente y se atenúa antes de llegar a la cámara. Por eso lo medido mezcla dos incógnitas: la actividad $f$ y el coeficiente de atenuación lineal $mu$. Sin corrección, las estructuras profundas aparecen artificialmente frías y la cuantificación queda sesgada, por ejemplo con falsos defectos de perfusión en SPECT cardíaco @zaidi2003. A la energía de emisión $E_gamma$ (208 keV para el fotopico principal de $""^(177)"Lu"$, el radionúclido de este trabajo) modelamos la adquisición con la transformada de Radon atenuada:

$
p(s,theta) = integral_(L(s, theta)) f(bold(x)) thin
  exp(- integral_(bold(x))^"det" mu_(E_gamma)(y) d y) d x
  + eta wide eta ~ "Poisson,"
$
Estimar $f$ y $mu$ conjuntamente desde $p$ está mal condicionado, porque $mu$ no se puede determinar solo con la emisión @zaidi2003. La práctica clínica mide $mu$ con una CT, que entrega $-ln(I\/I_0)=integral mu thin d l$ a una energía efectiva de ≈70 keV, y la traslada a $E_gamma$ mediante una conversión $mu_(E_gamma)=g("HU")$, un enfoque estudiado desde los primeros trabajos con SPECT y CT @lacroix1994. La línea base clásica sin CT es el método de Chang, que supone $mu$ uniforme @chang1978. Compararemos tres conversiones: un escalamiento simple respecto del agua, una extrapolación logarítmica en energía, $ln mu(E)=a+b ln E$, y la conversión bilineal, que usa pendientes distintas para tejido blando y hueso @kinahan1998 @brown2008.

La relevancia clínica del SPECT/CT es doble. En una sola sesión entrega información anatómica y funcional, y el mapa de $mu$ derivado de la CT reduce los defectos aparentes causados por atenuación @beyer2011. Su costo es una dosis adicional y la dependencia de un buen registro entre ambas adquisiciones. En terapia con $""^(177)"Lu"$-DOTATATE, además, la actividad cuantificada en cada órgano es la base de la dosimetría, por lo que un sesgo en $mu$ se traduce directamente en un error de dosis.

*Objetivos.* El objetivo general es cuantificar cuánto depende la actividad reconstruida de la conversión HU → $mu$. Los objetivos específicos son: (i) implementar y verificar las tres conversiones y la corrección de Chang; (ii) medir su efecto en un fantoma digital con actividad conocida, siguiendo la retroalimentación de la presentación de avance; (iii) compararlas en datos clínicos de $""^(177)"Lu"$-DOTATATE frente al mapa de atenuación del fabricante; y (iv) evaluar su sensibilidad al contraste yodado, a la energía efectiva de la CT y a la desalineación entre CT y SPECT.

*Contribución del equipo.* Los modelos de conversión, la corrección de Chang y el algoritmo OSEM provienen de la literatura @chang1978 @kinahan1998 @brown2008. El equipo implementó las tres conversiones, la corrección de Chang, el fantoma digital con su proyector atenuado y su reconstrucción, las métricas y los experimentos de validación, sensibilidad y desalineación. Los datos clínicos provienen del conjunto público de @dewaraja2021, y su lectura y reconstrucción 3D usan la biblioteca PyTomography @polson2025. Ver la @tab:componentes.

= 2. Presentación de la solución propuesta
Para corregir la atenuación fotónica en estudios SPECT a partir de imágenes de tomografía computarizada (CT), es necesario transformar los valores de unidades Hounsfield ($"HU"$) adquiridos a una energía efectiva de rayos X ($E_"CT" approx 70 "keV"$) hacia coeficientes de atenuación lineal $mu$ correspondientes a la energía de emisión del radionúclido ($E_gamma$) @patton2008. En este trabajo se implementan y comparan tres modelos matemáticos de conversión para estimar el mapa de atenuación a partir de la CT @kinahan1998 @brown2008:

1. *Escalamiento simple:* Parte de la hipótesis de que la razón entre el coeficiente de atenuación lineal de un tejido y el del agua se mantiene aproximadamente constante entre ambas energías. A partir de la definición de las unidades Hounsfield, $ "HU" = 1000 dot (mu(E_"CT") - mu_"agua"(E_"CT")) / mu_"agua"(E_"CT") $, se despeja directamente la relación lineal respecto al agua:
$ mu(E_gamma) = mu_"agua"(E_gamma) (1 + "HU" / 1000) $

2. *Modelo bilineal:* Refina la estimación anterior separando el comportamiento de los tejidos en dos regímenes según su densidad radiológica @patton2008 @kinahan1998. Para valores inferiores o iguales al agua ($"HU" <= 0$, correspondiente a aire, pulmón y tejido adiposo) aplica el escalamiento simple, mientras que para tejidos densos ($"HU" > 0$, mezclas de tejido blando y hueso) ajusta la pendiente utilizando los coeficientes conocidos del hueso cortical y el agua @patton2008:
$ mu(E_gamma) = cases(
  mu_"agua"(E_gamma) dot (1 + "HU" / 1000) & "si " "HU" <= 0,
  mu_"agua"(E_gamma) + "HU" dot (mu_"agua"(E_"CT") dot [mu_"hueso"(E_gamma) - mu_"agua"(E_gamma)]) / (1000 dot [mu_"hueso"(E_"CT") - mu_"agua"(E_"CT")]) & "si " "HU" > 0
) $

3. *Extrapolación logarítmica:* Modela la probabilidad de atenuación fotónica según el nivel energético mediante una relación lineal en escala logarítmica, $ln(mu(E)) = a + b dot ln(E)$ @brown2008. Al evaluar y restar esta expresión entre la energía de SPECT y la de CT, se obtiene una ley de potencias en función del cociente energético:
$ mu(E_gamma) = mu(E_"CT") dot (E_gamma / E_"CT")^b $
Como el exponente depende del material, se calcula para el agua y el hueso cortical con sus coeficientes del NIST, $b_m = ln(mu_m (E_gamma) \/ mu_m (E_"CT")) \/ ln(E_gamma \/ E_"CT")$. Para $"HU" <= 0$ se usa $b_"agua"$, con lo que el modelo coincide con el escalamiento simple, y para $"HU" > 0$ el exponente se interpola linealmente en HU entre $b_"agua"$ y $b_"hueso"$.

*Corrección de Chang.* Como línea base sin CT, se supone $mu = mu_0$ uniforme dentro del contorno del cuerpo y la imagen reconstruida se divide por el factor de atenuación promedio sobre las $M$ direcciones de proyección @chang1978:
$ f_"C" (bold(x)) = f(bold(x)) / (1/M sum_(m=1)^M exp(-mu_0 thin ell_m (bold(x)))) $
donde $ell_m (bold(x))$ es la distancia desde $bold(x)$ hasta el borde del cuerpo en la dirección $m$.
// TODO: confirmar el valor de mu_0 usado (¿mu del agua a 208 keV?) y que Chang se aplica sobre la imagen reconstruida sin corrección.

El mapa $mu$ se incorpora en la reconstrucción OSEM, un estimador de máxima verosimilitud. Las cuentas de cada bin $i$ siguen una distribución de Poisson, $p_i tilde "Poisson"(overline(y)_i)$, con valor esperado $overline(y) = A_mu f + r$. Aquí $A_mu$ es la matriz del sistema, cuyo elemento $(i, j)$ es la contribución del vóxel $j$ al bin $i$ multiplicada por el factor de atenuación $exp(-integral mu)$ de la ecuación (1), y $r$ es la estimación de los fotones dispersos. Se busca la actividad $f >= 0$ que maximiza la log-verosimilitud:
$ hat(f) = arg max_(f >= 0) sum_i [p_i ln overline(y)_i (f) - overline(y)_i (f)] $
OSEM divide las proyecciones en subconjuntos ordenados $k = 1, dots, K$ y en cada subiteración corrige la imagen comparando su proyección con los datos $p_k$:
$ f^((n,k)) = f^((n,k-1)) / (A_k^T 1) A_k^T [ p_k / (A_k f^((n,k-1)) + r_k) ] $

= 3. Descripción de la implementación práctica de la solución
*Datos clínicos.* Se usó el conjunto público de @dewaraja2021, con estudios SPECT/CT de pacientes tratados con $""^(177)"Lu"$-DOTATATE en un equipo Siemens Intevo. Se usaron 2 pacientes (4 y 6) con 4 tiempos de adquisición cada uno, es decir, 8 estudios. Cada estudio incluye las proyecciones crudas en formato DICOM, la CT, el mapa $mu$ calculado por el fabricante, que se usa como referencia, y los VOI segmentados de hígado, riñones, bazo (solo en el Paciente 4) y lesiones.
// TODO: indicar la licencia del dataset.

*Datos simulados.* Se construyó un fantoma digital 2D de un corte abdominal, con su CT en HU y su mapa $mu$ real a 208 keV. Sus proyecciones se calcularon con un proyector atenuado propio y se les agregaron cinco realizaciones independientes de ruido de Poisson.
// TODO: indicar tamaño de la grilla, tamaño de píxel, número de ángulos y cuentas totales del fantoma.

*Procedimiento.* Sobre cada estudio clínico se aplican cinco etapas:
1. Lectura de las proyecciones DICOM y selección de la ventana del fotopico de 208 keV.
2. Estimación de los fotones dispersos $r$ con las dos ventanas energéticas laterales al fotopico.
3. Alineación de la CT con la geometría del SPECT y conversión de las HU a $mu(E_gamma)$ con cada una de las tres conversiones.
4. Reconstrucción OSEM sin corrección, con cada mapa $mu$ y con la corrección de Chang @chang1978 @polson2025.
5. Cálculo de la actividad en cada VOI y comparación con la reconstrucción que usa el mapa del fabricante.

Todas las reconstrucciones de un mismo experimento usan los mismos parámetros de OSEM y la misma estimación de dispersión, de modo que la única diferencia entre los métodos es el mapa $mu$. La @tab:componentes resume qué implementó el equipo y qué paquetes públicos se usaron.
// TODO: indicar iteraciones × subconjuntos de OSEM (fantoma y datos clínicos) y cómo se eligieron.

#figure(
  table(
    columns: 2,
    align: (left, left),
    table.header([*Componente*], [*Origen*]),
    [Conversiones HU → $mu$ y corrección de Chang], [Implementación propia (NumPy)],
    [Fantoma digital, proyector atenuado 2D y MLEM/OSEM 2D], [Implementación propia (NumPy, SciPy)],
    [Métricas (sesgo, NRMSE, actividad en VOI) y desplazamientos de la CT], [Implementación propia (NumPy, SciPy, pandas)],
    [Lectura DICOM, estimación de dispersión, modelo del sistema y OSEM 3D clínico], [PyTomography @polson2025],
    [Figuras], [Matplotlib],
  ),
  caption: [Componentes implementados por el equipo y paquetes públicos usados.],
) <tab:componentes>
// TODO: revisar que la división de la tabla coincida con el código del repositorio.

= 4. Presentación de resultados

== 4.1. Diseño experimental
Los experimentos comparan los cinco casos descritos en la sección 3 (sin corrección, Chang y las tres conversiones derivadas de la CT) en tres niveles de complejidad creciente:

1. *Conversión HU → $mu$ aislada:* error relativo $epsilon_mu = (hat(mu) - mu_"NIST") \/ mu_"NIST"$ respecto del NIST @hubbell2004 a 208 keV, más materiales fuera de la calibración (tejidos ICRU-44 y agua con yodo) y la sensibilidad a la energía efectiva de la CT.
2. *Datos simulados:* sesgo de la actividad en cuatro regiones del fantoma y NRMSE de la imagen, como media ± desviación estándar sobre las cinco realizaciones de ruido. La reconstrucción con el mapa $mu$ real del fantoma ("$mu$ real") se usa como referencia ideal, para separar el efecto del mapa de atenuación de los errores propios de OSEM.
3. *Datos clínicos:* diferencia de la actividad en los VOI respecto de la reconstrucción con el mapa $mu$ del fabricante, como media y rango sobre los 8 estudios, y efecto de desplazar la CT respecto del SPECT.

== 4.2. Verificación del código
Las siete verificaciones de `main.ipynb` (@tab:verificaciones, Anexo A) se cumplen dentro de su tolerancia: el operador atenuado y las conversiones reproducen sus casos límite con diferencias del orden de $10^(-16)$, el factor de Chang difiere en 0,53 % de su solución analítica en un disco uniforme, MLEM conserva las cuentas y OSEM sin ruido recupera un disco atenuante con 0,20 % de error. Con el $mu$ real y sin ruido, la reconstrucción del fantoma recupera el hígado y el tejido blando con un sesgo máximo de 0,17 %, pero las lesiones hepática y ósea quedan en +2,5 % y +6,8 %.

== 4.3. Conversión de HU a coeficientes de atenuación
La @fig:conversiones compara las tres conversiones con la referencia del NIST, construida con mezclas lineales de los tejidos de referencia, y la @tab:error_mu resume el error en puntos representativos.

#figure(
  placement: auto,
  image("results/A_conversiones_HU_mu.png", width: 100%),
  caption: [Izquierda: coeficiente de atenuación lineal a 208 keV estimado por cada conversión en función de las HU medidas a 70 keV. La curva gris es la referencia NIST obtenida con mezclas de tejidos; los marcadores indican pulmón (círculo), tejido blando (cuadrado) y hueso cortical (triángulo). Derecha: error relativo de cada conversión respecto de la referencia NIST. El eje vertical se cortó en 40 %.],
) <fig:conversiones>

#figure(
  placement: auto,
  table(
    columns: 6,
    align: center + horizon,
    table.header(
      [*Tejido*], [*HU*], [*$mu_"NIST"$ [cm⁻¹]*], [*Escalam.*], [*Bilineal*], [*Logarít.*],
    ),
    [Agua], [0], [0,1351], [0,00 %], [0,00 %], [0,00 %],
    [Pulmón ($rho$ = 0,26 g/cm³)], [−741], [0,0348], [+0,35 %], [+0,35 %], [+0,35 %],
    [Tejido blando], [53], [0,1419], [+0,23 %], [−2,19 %], [−0,93 %],
    [Hueso trabecular (30 % cortical)], [515], [0,1736], [+17,93 %], [−1,25 %], [+5,38 %],
    [Hueso cortical], [1594], [0,2474], [+41,62 %], [0,00 %], [0,00 %],
  ),
  caption: [Tejidos de referencia, sus HU a 70 keV y su coeficiente de atenuación a 208 keV según el NIST @hubbell2004, y error relativo $epsilon_mu$ de cada conversión respecto de ese valor.],
) <tab:error_mu>

Para $"HU" <= 0$ las tres conversiones coinciden, con un error de +0,35 %. Para $"HU" > 0$, el escalamiento simple sobrestima $mu$ de forma creciente hasta +41,6 % en el hueso cortical. La logarítmica sobrestima las mezclas tejido blando--hueso, con un máximo cercano a +6 % alrededor de 700 HU, y la bilineal subestima levemente, con un máximo de −2,2 % en el tejido blando; ambas son exactas en el hueso cortical. Fuera de los puntos de calibración (@fig:validacion, Anexo A), los tejidos ICRU-44 quedan entre −2,9 % y +0,2 % con las tres conversiones, pero el agua con 20 mg/mL de yodo produce errores de +44,6 % con el escalamiento, +29,1 % con la logarítmica y +21,0 % con la bilineal. Si la energía efectiva real de la CT fuera 60 u 80 keV en vez de 70 keV, el error en el hueso cortical llegaría a +60,3 % y +27,2 % con el escalamiento, +13,2 % y −4,8 % con la logarítmica, y +9,7 % y −7,5 % con la bilineal, mientras que en los tejidos blandos se mantiene bajo 4 %.

== 4.4. Resultados con datos simulados
La @fig:fantoma muestra el fantoma y el error del mapa $mu$ de cada conversión. Este error se concentra en la vértebra, donde el escalamiento simple sobrestima $mu$, mientras que en el resto del fantoma los tres mapas son prácticamente iguales al real.

#figure(
  placement: auto,
  image("results/B_fantoma_y_mu_maps.png", width: 100%),
  caption: [Fantoma digital. De izquierda a derecha: actividad real $f$, CT simulada en HU, mapa $mu$ real a 208 keV y error relativo del mapa $mu$ obtenido con cada conversión respecto del real. Los tres mapas de error comparten la escala de colores (±40 %).],
) <fig:fantoma>

La @fig:recon_sim muestra las reconstrucciones de una realización y la @tab:sesgo_sim el sesgo respecto de la verdad. Sin corrección, la actividad se subestima entre 73 % y 79 %, y Chang deja sesgos de −7,5 % a −20,6 %. Las tres conversiones dejan el hígado y el tejido blando con sesgos de entre −2,5 % y +0,5 %, pero en la lesión ósea el sesgo es de +15,2 % con el escalamiento, +7,5 % con la logarítmica y +4,0 % con la bilineal. La reconstrucción con el $mu$ real también sobrestima las lesiones (+2,3 % y +5,8 %), y el NRMSE es similar en todos los métodos corregidos (23,7 % a 24,9 %).

#figure(
  placement: auto,
  image("results/B_reconstrucciones.png", width: 100%),
  caption: [Actividad verdadera y reconstrucciones OSEM de una realización de ruido del fantoma con cada mapa de atenuación. Todas las imágenes usan la misma escala de intensidades (cuentas por píxel).],
) <fig:recon_sim>

#figure(
  placement: auto,
  table(
    columns: 6,
    align: center + horizon,
    table.header(
      [*Método*], [*Lesión hepática*], [*Lesión ósea*], [*Hígado (fondo)*], [*Tejido blando*], [*NRMSE*],
    ),
    [Sin corrección], [−78,1 ± 0,4], [−74,9 ± 0,6], [−78,8 ± 0,2], [−73,3 ± 0,2], [77,7 ± 0,1],
    [Chang], [−7,5 ± 1,5], [−10,9 ± 2,1], [−9,3 ± 0,9], [−20,6 ± 0,8], [24,9 ± 0,6],
    [Escalamiento], [2,7 ± 1,8], [15,2 ± 2,2], [0,5 ± 1,1], [0,0 ± 1,0], [24,9 ± 0,7],
    [Bilineal], [−0,5 ± 1,7], [4,0 ± 2,0], [−2,5 ± 1,1], [−2,2 ± 1,0], [23,7 ± 0,7],
    [Logarítmica], [1,1 ± 1,8], [7,5 ± 2,1], [−1,0 ± 1,1], [−0,9 ± 1,0], [24,1 ± 0,7],
    [$mu$ real], [2,3 ± 1,8], [5,8 ± 2,0], [0,1 ± 1,1], [0,1 ± 1,0], [24,2 ± 0,7],
  ),
  caption: [Sesgo de la actividad reconstruida respecto de la verdad en cada región del fantoma y NRMSE de la imagen completa, en %. Media ± desviación estándar sobre cinco realizaciones de ruido de Poisson.],
) <tab:sesgo_sim>

Para aislar el efecto del mapa de atenuación, cada método se comparó con la reconstrucción con el $mu$ real a partir de los mismos datos. En la lesión hepática, las tres conversiones quedan a menos de 3 % (+0,4 % con el escalamiento, −1,1 % con la logarítmica y −2,7 % con la bilineal) y Chang a −9,6 %. En la lesión ósea, las diferencias son de +8,9 %, +1,6 %, −1,7 % y −15,8 %, respectivamente. Para las tres conversiones, estas diferencias varían menos de 0,1 % entre realizaciones, porque todos los métodos se reconstruyen desde los mismos datos.

== 4.5. Resultados con datos clínicos
La @fig:mu_clinico compara los mapas $mu$ de cada conversión con el del fabricante en un corte del Paciente 4; las mayores diferencias aparecen en el contorno del cuerpo, las interfaces pulmón--tejido, el hueso y la camilla. Al promediar por tejido sobre los 8 estudios, en el pulmón ($"HU" < -400$) los tres mapas quedan entre 8,0 % y 11,8 % bajo el del fabricante, y en el tejido blando ($-100 < "HU" < 100$) quedan entre +1,9 % y +4,0 % sobre él. En el hueso ($"HU" > 300$), la diferencia es de +2,9 % a +7,7 % con la bilineal, de +9,2 % a +14,4 % con la logarítmica y de +21,7 % a +27,5 % con el escalamiento.
// TODO: confirmar qué tiempo (scan) del Paciente 4 se muestra en las figuras de mapas mu y reconstrucciones.

#figure(
  placement: auto,
  image("results/C_mu_maps.png", width: 100%),
  caption: [Mapas de atenuación a 208 keV de un corte axial del Paciente 4 @dewaraja2021. Fila superior: mapas obtenidos con cada conversión y mapa del fabricante. Fila inferior: diferencia entre cada conversión y el mapa del fabricante, expresada en porcentaje del $mu$ del agua a 208 keV, con la misma escala para los tres mapas (±20 %), y CT original en HU.],
) <fig:mu_clinico>

#figure(
  placement: auto,
  image("results/C_reconstrucciones.png", width: 100%),
  caption: [Reconstrucciones OSEM del Paciente 4 @dewaraja2021. Fila superior: corte axial; fila inferior: corte coronal. Chang, bilineal y fabricante comparten la misma escala de intensidades; la reconstrucción sin corrección usa una escala propia, porque en la escala común aparecería casi negra.],
) <fig:recon_clinico>

La @fig:recon_clinico muestra las reconstrucciones del Paciente 4; las de escalamiento y logarítmica se omiten por ser visualmente indistinguibles de la bilineal. En los VOI (@fig:vois), sin corrección la actividad queda en promedio entre 73,5 % y 78,9 % bajo la referencia. Con Chang, la diferencia media va de −3,7 % a +2,0 %, pero en las lesiones su rango va de −9,5 % a +18,3 %. Las tres conversiones quedan a menos de 2 % de la referencia en todos los VOI: el escalamiento entre −0,5 % y +1,9 %, la logarítmica entre −1,0 % y +0,3 % y la bilineal entre −1,9 % y −0,3 %.

#figure(
  placement: auto,
  image("results/C_vois.png", width: 100%),
  caption: [Diferencia de la actividad en los VOI respecto de la reconstrucción con el mapa $mu$ del fabricante. (a) Sin corrección. (b) Chang y las tres conversiones derivadas de la CT. Las barras indican la media y las líneas el rango (mínimo y máximo) sobre 2 pacientes × 4 tiempos. El bazo solo está segmentado en el Paciente 4.],
) <fig:vois>

== 4.6. Efecto de la desalineación CT--SPECT
Para medir el efecto de un error de registro, se desplazó el mapa $mu$ respecto del SPECT en ±5, ±10 y ±15 mm en dirección cráneo-caudal, que representa el movimiento respiratorio, y en ±10 mm en dirección antero-posterior (@fig:desalineacion). En dirección cráneo-caudal, los riñones y el bazo cambian menos de 3 %, mientras que el hígado cambia hasta −9,1 % y las lesiones hasta −15,9 % con −15 mm; el efecto es asimétrico, ya que con +15 mm el cambio máximo en las lesiones es de +9,5 %. En dirección antero-posterior, un desplazamiento de 10 mm cambia la actividad de los riñones y el bazo entre 3,2 % y 9,4 %, la del hígado entre 2 % y 4 % y la de las lesiones hasta 16,4 %, con un signo que depende de la ubicación del VOI.
// TODO: indicar con qué conversión se construyó el mapa mu desplazado y en qué tiempo de cada paciente.

#figure(
  placement: auto,
  image("results/C_desalineacion.png", width: 100%),
  caption: [Cambio de la actividad en cada VOI al desplazar el mapa de atenuación respecto del SPECT, relativo a la reconstrucción sin desplazamiento. (a) Desplazamiento cráneo-caudal (positivo hacia craneal). (b) Desplazamiento antero-posterior (positivo hacia posterior). Línea continua: Paciente 4; línea segmentada: Paciente 6.],
) <fig:desalineacion>

= 5. Evaluación crítica de la solución

== 5.1. Análisis de resolución del problema
La corrección basada en CT resuelve la parte principal del problema. Sin ella, la actividad se subestima en torno a 75 % (@tab:sesgo_sim, @fig:vois), mientras que con cualquiera de las tres conversiones el fantoma queda dentro de 2,5 % en hígado y tejido blando, y los pacientes a menos de 2 % del mapa del fabricante. Chang, en cambio, solo funciona donde el supuesto de $mu$ uniforme es razonable. Su error en el tejido blando y la lesión ósea del fantoma, y su amplio rango en las lesiones clínicas, muestran que el problema de fondo es la heterogeneidad de $mu$, que un modelo uniforme no puede representar @chang1978 @zaidi2003.

Sin embargo, la solución no resuelve el problema por completo. Incluso con el $mu$ real, las lesiones del fantoma quedan sobrestimadas, también sin ruido, por efectos de la discretización y de la reconstrucción OSEM, no de la atenuación; este error es del mismo orden que la diferencia entre la bilineal y la logarítmica. Además, el NRMSE casi no distingue entre los métodos corregidos porque está dominado por el ruido de Poisson, por lo que el sesgo regional es la métrica más informativa. Por último, el registro entre CT y SPECT introduce errores mayores que la elección de la conversión, como se discute a continuación.

== 5.2. Impacto clínico y trade-offs
*Elección de la conversión.* La conversión importa sobre todo cuando hay hueso en el camino de los fotones. En el fantoma, el escalamiento sobrestima la lesión ósea en +8,9 % respecto del $mu$ real, frente a menos de 2 % con la bilineal y la logarítmica (sección 4.4). En los pacientes las diferencias quedan bajo 2 %, aunque los mapas difieren hasta 27 % en el hueso (@fig:mu_clinico), porque los VOI son órganos y lesiones abdominales cuyas proyecciones atraviesan principalmente tejido blando. Para la dosimetría de riñones e hígado en terapia con $""^(177)"Lu"$, la elección tendría entonces poco impacto, pero sí importaría en lesiones óseas, frecuentes en tumores neuroendocrinos. Como la bilineal es la más robusta en hueso y tiene el mismo costo computacional que las otras, no hay un trade-off que justifique usar el escalamiento simple.

*Registro entre CT y SPECT.* La desalineación fue la fuente de error más importante: desplazamientos de 10 a 15 mm, comparables al movimiento respiratorio, cambian la actividad hasta 16 % en las lesiones y 9 % en los riñones y el bazo (@fig:desalineacion), varias veces más que la diferencia entre conversiones. Es un trade-off propio del SPECT/CT: la CT dura segundos y el SPECT varios minutos con respiración libre, de modo que el mapa $mu$ representa un instante del ciclo respiratorio y la emisión un promedio @patton2008.

*Dosis y protocolo de CT.* La corrección exige una CT adicional, con su dosis asociada @beyer2011. Esa CT debe adquirirse sin contraste, porque el yodo eleva las HU a la energía de la CT casi sin cambiar la atenuación a 208 keV, lo que produce sobrestimaciones de 21 % a 45 % (sección 4.3). Además, la sensibilidad a la energía efectiva obliga a calibrar la conversión para cada equipo y protocolo (kVp y filtración), lo que limita su generalización a otros escáneres.

== 5.3. Comparación con la literatura
Los resultados son consistentes con la motivación de la conversión bilineal: un único factor de escala no puede representar a la vez el tejido blando y el hueso, porque la dependencia de $mu$ con la energía es distinta en ambos @kinahan1998, y la @fig:conversiones reproduce ese comportamiento a 208 keV. Brown et al. estudiaron la relación entre $mu$ y HU para radionúclidos de SPECT con el mismo objetivo de construir mapas $mu$ @brown2008, lo que refleja, igual que nuestra prueba de sensibilidad, que la conversión depende de la energía y debe calibrarse. Los efectos de la desalineación y del contraste yodado corresponden a limitaciones conocidas de la corrección basada en CT @zaidi2003 @patton2008. Una comparación numérica directa no es posible, porque esos trabajos usan otros radionúclidos, fantomas y equipos.

== 5.4. Limitaciones del estudio
Los datos clínicos son solo 2 pacientes con 4 tiempos, y el bazo está segmentado en uno, por lo que los rangos no representan una población. La referencia clínica es el mapa del fabricante, así que esos resultados miden concordancia con el método comercial y no exactitud, que solo se evaluó en un fantoma 2D con regiones uniformes y cinco realizaciones de ruido. La desalineación se estudió solo con traslaciones rígidas, aunque la respiración deforma los órganos, y la energía efectiva de 70 keV se supuso sin medirla en el equipo. Por último, el sesgo regional y el NRMSE no miden la utilidad diagnóstica ni el efecto sobre la dosis absorbida, que es la magnitud que interesa en terapia.
// TODO: confirmar si la simulación incluye dispersión y respuesta del colimador; si no, agregarlo como limitación.

= 6. Conclusiones
Respecto de los objetivos planteados: (i) las tres conversiones y la corrección de Chang se implementaron y verificaron con casos límite y soluciones analíticas. (ii) En el fantoma, la corrección basada en CT elimina la subestimación de cerca de 75 %, y la bilineal es la conversión más robusta, sobre todo en hueso, donde el escalamiento simple sobrestima la lesión ósea en casi 9 % respecto del $mu$ real. (iii) En los datos clínicos de $""^(177)"Lu"$, las tres conversiones concuerdan con el mapa del fabricante dentro de 2 % en hígado, riñones, bazo y lesiones, mientras que Chang presenta diferencias de hasta 18 %. (iv) Las conversiones son sensibles al contraste yodado y a la energía efectiva de la CT, y una desalineación de 10 a 15 mm cambia la actividad hasta 16 %, más que cualquier diferencia entre conversiones.

En consecuencia, recomendamos usar la conversión bilineal con una CT sin contraste calibrada para el equipo, y priorizar el registro entre CT y SPECT por sobre la elección del modelo de conversión. Como trabajo futuro se propone usar fantomas 3D con dispersión y respuesta del colimador, más pacientes con lesiones óseas, corregir el movimiento respiratorio y extender el análisis a la dosis absorbida.

#bibliography("bibliography.yml", style: "ieee", title: "7. Referencias", full: true)
*Declaración de IA*

Se utiliza gemini para mejorar la redacción y ortografía de lo presentado en el informe.

Se utiliza Claude para redacción, ortografía y ayuda a traspasar contenido a lenguaje de typst para poder desarrollarlo, además fue la herramienta utilizada para ayudar en la realización de código.
#pagebreak()
= Anexo A. Resultados complementarios

#figure(
  table(
    columns: 4,
    align: (left, left, center, center),
    table.header(
      [*ID*], [*Verificación*], [*Valor obtenido*], [*Tolerancia*],
    ),
    [V1], [Matriz del sistema atenuado $A_mu$ vs. proyección directa (máx. diferencia relativa)], [$7,7 times 10^(-16)$], [$10^(-12)$],
    [V2], [Logarítmica con un único exponente $b$ igual al escalamiento simple (máx. diferencia, cm⁻¹)], [$1,1 times 10^(-16)$], [$10^(-12)$],
    [V3], [Bilineal y logarítmica exactas en agua y hueso cortical (máx. error relativo)], [$1,1 times 10^(-16)$], [$10^(-12)$],
    [V4], [Factor de Chang vs. solución analítica en un disco de $R = 10 "cm"$ (máx. error)], [0,53 %], [1 %],
    [V5], [MLEM conserva las cuentas, $|sum A f \/ sum p - 1|$], [0,0], [$10^(-10)$],
    [V6], [OSEM sin ruido recupera la media de un disco atenuante (máx. error)], [0,20 %], [1 %],
    [V7], [Reconstrucción con $mu$ real y sin ruido recupera hígado y tejido blando del fantoma (máx. sesgo)], [0,17 %], [1 %],
  ),
  caption: [Verificaciones del código ejecutadas en `main.ipynb`. En V7, las lesiones hepática y ósea presentan sesgos de +2,5 % y +6,8 % aun sin ruido y con el $mu$ real, por lo que no se incluyen en la tolerancia.],
) <tab:verificaciones>

#figure(
  image("results/A_validacion_tejidos.png", width: 100%),
  caption: [(a) Error relativo de $mu$ a 208 keV en materiales que no se usan para calibrar las conversiones: tejidos ICRU-44 (círculos) y agua con yodo de 5, 10 y 20 mg/mL (cuadrados). Las curvas claras repiten el error de la @fig:conversiones. (b) Error en el hueso cortical cuando la energía efectiva real de la CT varía entre 60 y 80 keV, mientras las conversiones suponen 70 keV. La línea segmentada es el error máximo en tejidos blandos de las tres conversiones.],
) <fig:validacion>