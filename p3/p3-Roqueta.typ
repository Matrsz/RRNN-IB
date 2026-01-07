#import "@preview/charged-ieee:0.1.4": ieee

#show: ieee.with(
  title: [Práctica 3: Estadística de Tren de Spikes],
  abstract: [ 
    En este trabajo se analizaron los resultados de un experimento en el cual una neurona es estimulada con una forma de onda fija. A partir de la distribución de número de spikes y del inter-spike interval en cada realización se estiman el factor de Fano y el coeficiente de variabilidad para evaluar si el proceso de disparos es un proceso de renewal, concluyendo que no lo es. En función de los inter-spike intervals se calcula la tasa de disparos dependiente del tiempo y se estima un filtro lineal equivalente que relaciona el estímulo con la respuesta neuronal. Se analiza el filtro estimado en el dominio del tiempo y de la frecuencia, identificando un retardo temporal característico de aproximadamente 10 ms y un comportamiento pasa bajos con banda de paso de aproximadamente 100 Hz.
  ],
  authors: (
    (
      name: "Matías Roqueta",
      organization: [Instituto Balseiro],
      email: "matias.roqueta@ib.edu.ar"
    ),
  ),
  figure-supplement: [Fig.],
)

#set math.mat(delim: "[")

#show figure.where(
  kind: table
): set figure.caption(position: top, separator: auto)


= Análisis preliminar de datos

Se han provisto los archivos _stimulus.dat_, el cual contiene una forma de onda, y _spikes.dat_, el cual contiene 128 respuestas neuronales al estímulo. Interesa analizar la relación entre el estímulo y su respuesta, para lo cual comenzamos con una examinación preliminar de la información provista. Esto se muestra en forma de raster plot en la @fig:estimulo-spikes.

#figure(
  placement: none,
  image("pics/estimulo_y_spikes.png"),
  caption: [Gráfica del estímulo junto con raster plot de las respuestas en spikes de cada realización.]
) <fig:estimulo-spikes>

A partir de el análisis preliminar observa cualítativamente que existe una cierta regularidad en las respuestas de cada realización, incentivando un análisis cuantitativo. 

= Análisis de proceso de renewal

En una primera instancia se analizan las características de las realizaciones. Particularmente, se analiza la distribución del número de spikes por realización, y de el tiempo de espera entre cada spike (inter-spike interval). Histogramas de estas estadísticas se presentan en @fig:hist_numspikes y @fig:hist_isis respectivamente.

#figure(
  placement: none,
  image("pics/hist_numspikes.png", width: 70%),
  caption: [Histograma del número de spikes sobre 128 realizaciones.]
) <fig:hist_numspikes>

#figure(
  placement: none,
  image("pics/hist_isis.png", width: 70%),
  caption: [Histograma de valores de ISI sobre 128 realizaciones.]
) <fig:hist_isis>

A partir de la distribución del número de spikes en cada realización se puede estimar el factor de Fano, definido como la varianza del número de spikes sobre la media del número de spikes,
$
  "FF" = sigma^2_N / mu_N.
$

Por otra parte, a partir de la distribución de los inter-spike intervals se puede estimar el coeficiente de variabilidad, definido como el desvío estándar del inter-spike interval sobre la media del inter-spike interval,
$
  "CV" = sigma_"ISI"/mu_"ISI".
$
Para los datos provistos se obtuvieron un factor de Fano $"FF"= 1.57$ y un coeficiente de variabilidad $"CV" = 0.66$.

Estos valores permiten calcular si el tren de spikes es un proceso de renewal, los cuales son una generalización del proceso de Poisson.

Si se definen las variables aleatórias $T_i$ como los tiempos de espera entre el evento $i-1$ y el evento $i$, los procesos de renewal están definidos por las siguientes propiedades:

- $T_i$ independientes entre sí
- $T_i$ idénticamente distribuídos

A partir de estas propiedades se puede demostrar que para los procesos de renewal, el factor de Fano y el coeficiente de variabilidad cumplen la relación $"FF" = "CV"^2$. Se observa que para los valores de $"FF"$ y $"CV"$ estimados a partir de los datos provistos esta relación no se cumple, concluyendo que el tren de spikes *no* es un proceso de renewal.

= Tasa de spikes dependiente del tiempo

Analizando en mayor detalle el tren de spikes, se observa en @fig:estimulo-spikes que la tasa de disparos no es uniforme sino que varía con el tiempo en respuesta al estímulo. Interesa cuantificar la tasa de disparos en función del tiempo para eventualmente reconocer como ésta se ve afectada por el estímulo. Esto se aproxima contando el número de spikes en una ventana temporal y dividiendo por la longitud de la ventana, y promediando esta métrica sobre todas las realizaciones. 

La elección del tamaño de la ventana debe ser tal que en cada ventana se encuentren suficientes spikes como para obtener una estadística adecuada, pero no excesivamente larga tal que eso sacrifica resolución temporal. A partir del histograma presentado en @fig:hist_isis se analiza la distribución de ISIs para concluír que una ventana de $80 "ms"$ es adecuada. 


#figure(
  placement: none,
  image("pics/tasa_y_estimulo.png"),
  caption: [Estímulo y tasa de disparos dependiente del tiempo obtenida usando una ventana temporal de $80 "ms"$. La región gris resalta los tiempos menores a la longitud de la ventana, para los cuales los valores calculados de la tasa de disparos no son aún válidos.]
) <fig:tasa_estimulo>

= Filtro asociado a la neurona

A partir de la relación entre el estímulo y la tasa de disparos presentado en @fig:tasa_estimulo, se busca modelar a la neurona como un sistema LTI asociado a una respuesa al impulso, $h(t)$. Esto puede presentar complicaciones ya que tanto el estímulo como la tasa de disparos son procesos estocásticos y se cuenta con una única realización del estímulo. 

Sin embargo, si se desprecia la autocorrelación del estímulo, el problema se simplifica y la respuesta al impulso del filtro se puede aproximar encontrando la correlación entre el estímulo y la tasa de disparos. De esta correlación se ignoran las valores para $tau <= 0$, ya que el filtro necesariamente es un sistema causal. 

Una importante consideración para esta estimación es que solo se utilizan los valores temporales para los cuales la medición de la tasa de disparos es válida, es decir aquellos para timepos mayores a la longitud de la ventana. Los resultados se presentan a continuación. 

#figure(
  placement: none,
  image("pics/filtro_causal.png"),
  caption: [Respuesta al impulso del filtro asociado a la neurona, relacionando el estímulo con la tasa de disparos a través de un sistema lineal invariante en el tiempo.]
) <fig:filtro_h>

Un resultado interesante que se puede obtener de la respuesta al impulso presentada en la @fig:filtro_h es el retardo en la respuesta, definido como el tiempo en el cual la respuesta al impulso es máxima. Esto se puede interpretar como el tiempo que tarda la neurona en reaccionar ante un estímulo, y se encuentra que este retardo es de $tau = 10.8 "ms"$.

Otro análisis que se puede hacer respecto al filtro es caracterizar que tipo de filtro es. @fig:tasa_estimulo da motivos para suponer que es un filtro predominantemente pasa bajo, esto se puede verificar encontrando y graficando la respuesta en frecuencia del filtro obtenida a través de la transformada de Fourier de la respuesta al impulso. 

#figure(
  placement: none,
  image("pics/filtro_frecuencia.png"),
  caption: [Respuesta en frecuencia del filtro asociado a la neurona, graficada en módulo y fase.]
) <fig:filtro_H>

Analizando la respuesta en frecuencia del filtro presentada en @fig:filtro_H se observa que esta se extingue totalmente para $f >=100 "Hz"$. Esto indica que la neurona no registra componentes en frecuencia del estímulo a frecuencias mayores a los $100 "Hz"$ y es consistente con la intiuición que resultó de observar @fig:tasa_estimulo y reconocer un comportamiento pasa bajo. 

= Conclusiones 

El análisis realizado permitió caracterizar cuantitativamente la dinámica de disparo de una neurona estimulada por una señal determinista. Los valores obtenidos del factor de Fano ($"FF" = 1.57$) y del coeficiente de variabilidad ($"CV" = 0.66$) a partir de la distribución del número de spikes y del inter-spike interval muestran que la relación  $"FF"="CV"^2$ no se cumple, indicando que el proceso de spikes no puede describirse como un proceso de renewal.

Conocer la distribución de los inter-spike intervals permitió estimar la tasa de disparos dependiente del tiempo. Se evidenció una relación clara con el estímulo, lo cual motiva modelar la respuesta neuronal como la salida de un sistema lineal invariante en el tiempo. Se despreció la autocorrelación del estímulo permitiendo estimar la respuesta al impulso del filtro a partir de la correlación cruzada del estímulo y la tasa de disparos calculada. 

Analizando la región causal de la respuesta al impulso se encontró un retardo de aproximadamente $10.8 "ms"$, lo que refleja el tiempo característico de procesamiento neuronal. El análisis espectral del filtro reveló que la neurona no registra las componentes de alta frecuencia del estímulo, actuando como un filtro pasa bajos con frecuencia de corta aproximadamente $100 "Hz"$. Estos resultados son consistentes con las observaciones cualitativas de la tasa de disparos calculada junto al estímulo provisto.