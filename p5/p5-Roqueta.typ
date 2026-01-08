#import "@preview/charged-ieee:0.1.4": ieee

#show: ieee.with(
  title: [Práctica 4: Modelo de Hopfield],
  abstract: [ En el presente trabajo práctico se analiza el modelo de Hopfield tanto en su versión determinista como estocástica. Se implementan ambas versiones del modelo y se estudia su comportamiento en función del número de neuronas en la red y el número de patrones almacenados. En su versión determinista se compara la dinámica de actualización secuencial y paralela. Finalmente se analiza el comportamiento del modelo estocástico en función de la temperatura del sistema. 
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


= Modelo de Hopfield determinista <sec:deterministic_hopfield>

Consideremos un modelo de Hopfield determinista constuído con $p$ patrones de $N$ neuronas binarias, llamando $x_i^mu$ al valor de la neutrona $i in [1, N]$ en el patrón $mu in [1, p]$. La relación entre en el número de patrones y neuronas se denomina $alpha = p slash N$. 

Los pesos sinápticos entre las neuronas son dados por la matriz de conexiones $W$, construída con elementos 
$
w_(i j) = 1/N sum_(mu = 1)^p x_i^mu x_j^mu, " con " w_(i i) = 0
$

O bien, la matrix de conexiones se puede expresar matricialmente como la sumatoria de productos externos normalizados entre los patrones $x^mu$ 

$
W = 1/N sum_(mu = 1)^p x^mu (x^mu)^T, " con " w_(i i) = 0
$

Sea $display(s(t) = mat(s_1 (t), dots.c,  s_N (t)))$ el vector de estados de las neuronas en la red a tiempo $t$. La regla de actualización determinista en paralelo es dada por una simple ecuación matricial, que actualiza todas las neuronas simultáneamente. 
$
  s(t+1) = "sign"(W dot.c s(t))
$

Mientras que la regla de actualización secuencial surge de aplicar a $s(t)$ un proceso de $N$ actualizaciones del tipo
$
s_i <-  "sign"(inline(sum_(j=1)^N w_(i j) s_j ))
$
recorriendo todos los índices $i$ en orden arbitrario. Una vez terminado el proceso se obtiene $s(t+1)$.

== Comparación de Convergencia

En la @tab:convergence se registran la cantidad de patrones $p$, y el número de convergencias de la actualización secuencial (N. secuencial) y paralela (N. paralelo), así como la cantidad de convergencias al mismo punto fijo en ambas actualizaciones (Equivalentes).

De la tabla se concluye que la dinámica secuencial consistentemente va a converger a un punto fijo, mientras que la dinámica paralela no siempre converge. Se identifica que luego de cierto punto, al incrementar el valor de $alpha = p slash N$ el número de patrones para los cuales la dinámica paralela converge disminuye. Se observa además que si la dinámica paralela converge, lo hace al mismo punto fijo al cual converge la dinámica secuencial, lo cual implica que si la dinámica paralela converge esta es equivalente a la dinámica secuencial.

#figure(
  table(
    columns: 6,
    // Table styling is not mandated by the IEEE. Feel free to adjust these
    // settings and potentially move them into a set rule.
    align: (left, left,left, center, center, center),

    table.header([$N$],[$alpha$],[$p$],[N. secuencial],[N. paralelo],[Equivalentes]),
    [500], [0.12], [60], [60], [58], [58],
    [500], [0.14], [70], [70], [68], [68],
    [500], [0.16], [80], [80], [69], [69],
    [500], [0.18], [90], [90], [60], [60],
    [1000], [0.12], [120], [120], [117], [117],
    [1000], [0.14], [140], [140], [119], [119],
    [1000], [0.16], [160], [160], [95], [95],
    [1000], [0.16], [180], [180], [65], [65],
    [2000], [0.12], [240], [240], [229], [229],
    [2000], [0.14], [280], [280], [210], [210],
    [2000], [0.16], [320], [160], [95], [95],
    [2000], [0.18], [360], [360], [30], [30],
  ),
  caption: [Análisis de convergencia del modelo de Hopfield determinista para distintos valores de $N$ y $alpha$. ]
) <tab:convergence>

Finalmente se analiza el número de pasos que tarda en converger cada dinámica para determinados valores de $N$ y $alpha$, registrando estos valores en un histograma. 

// #figure(
//   placement: none,
//   image("pics/convergence_N500_alpha0.16.png"),
//   caption: [Tiempos hasta la convergencia con $N = 500$ y $alpha = 0.16$. ]
// ) <fig:convergence_50-0.12>
// #figure(
//   placement: none,
//   image("pics/convergence_N500_alpha0.18.png"),
//   caption: [Tiempos hasta la convergencia con $N = 500$ y $alpha = 0.18$. ]
// ) <fig:convergence_50-0.12>
// #figure(
//   placement: none,
//   image("pics/convergence_N1000_alpha0.14.png"),
//   caption: [Tiempos hasta la convergencia con $N = 1000$ y $alpha = 0.14$. ]
// ) <fig:convergence_50-0.12>
// #figure(
//   placement: none,
//   image("pics/convergence_N1000_alpha0.16.png"),
//   caption: [Tiempos hasta la convergencia con $N = 1000$ y $alpha = 0.16$. ]
// ) <fig:convergence_50-0.12>



== Análisis de Overlap

Habiendo verificado que en caso de convergencia ambas dinámicas son equivalentes se procede a analizar el overlap de cada patrón original con el punto fijo al cual converge, particularmente en el caso de la dinámica secuencial. El overlap es definido como $m^mu = 1/N sum_(i=1)^N x_i ^mu s_i ^ mu$ en donde $x^mu$ es el patrón original y $s^mu$ es el punto fijo al cual ese patrón converge.

Es claro que $m^mu$ varía entre $-1$ y $1$. Los casos límites son $m^mu = 1$ si $x^mu = s^mu$ y $m^mu = -1$ si $x^mu = - s^mu$ El overlap es una medida de "proximidad" entre dos estados, se dice que overlaps cercanos corresponde a patrones similares mientras que si el overlap es cercano entonces los patrones tienen poco en común. Algunos histogramas del overlap para diferentes valores de $N$ y $alpha$ se muestran a continuación.

// #figure(
//   placement: none,
//   image("pics/overlap_N500_alpha0.12.png"),
//   caption: [Overlap de punto fijo y estado inicial con $N = 500$ y $alpha = 0.12$. ]
// ) <fig:overlap_50-0.12>
// #figure(
//   placement: none,
//   image("pics/overlap_N500_alpha0.18.png"),
//   caption: [Overlap de punto fijo y estado inicial con $N = 500$ y $alpha = 0.18$. ]
// ) <fig:overlap_50-0.12>
// #figure(
//   placement: none,
//   image("pics/overlap_N1000_alpha0.12.png"),
//   caption: [Overlap de punto fijo y estado inicial con $N = 1000$ y $alpha = 0.12$. ]
// ) <fig:overlap_50-0.12>
// #figure(
//   placement: none,
//   image("pics/overlap_N1000_alpha0.18.png"),
//   caption: [Overlap de punto fijo y estado inicial con $N = 1000$ y $alpha = 0.18$. ]
// ) <fig:overlap_50-0.12>
// #figure(
//   placement: none,
//   image("pics/overlap_N2000_alpha0.12.png"),
//   caption: [Overlap de punto fijo y estado inicial con $N = 2000$ y $alpha = 0.12$. ]
// ) <fig:overlap_50-0.12>
// #figure(
//   placement: none,
//   image("pics/overlap_N2000_alpha0.18.png"),
//   caption: [Overlap de punto fijo y estado inicial con $N = 2000$ y $alpha = 0.18$. ]
// ) <fig:overlap_50-0.12>

Se observa en los histogramas que para valores de $alpha$ chicos dominan valores altos en el overlap con el estado original, $m^mu -> 1$, indicando que la red es capaz de recuperar los patrones originales con muy alta probabilidad. A medida que se incrementa $alpha$ aparecen valores de overlap menores en el histograma, indicando que existen patrones en la red que no son recordados correctamente. 

= Modelo de Hopfield estocástico

El modelo de Hopfield estocástico analizado parte del mismo principio que el determinista analizado anteriormente, con una regla de actualización definida por el producto del estado de la red con la matriz de pesos sinápticos $W$. Difiere en que introduce un término de ruido a la misma, obteniendo.
$
  s_i <-  "sign"(inline(sum_(j=1)^N w_(i j) s_j ) + eta_i ).
$

En donde $eta_i$ es una variable aleatoria gaussiana con media cero y varianza $T + 1 slash beta$. De esta espresión se obtiene la regla de actualización probabilística, en donde la probabilidad de que la neurona $i$ tome el valor $+1$ es dada por
$
  P[s_i = 1] = 1 / (1 + exp(-2 beta h_i) ), " con" h_i = inline(sum_(j=1)^N w_(i j) s_j)
$

Se observa que esta probabilidad es función de $beta$ y de $h_i$, y su comportamiento se muestra en fig:activacion para distintos valores de la temperatura $T = 1 slash beta$. Observar que al disminuír la temperatura la probabilidad en función de $h_i$ se aproxima a la función escalón, lo cual corresponde al caso de Hopfield determinista. 
// #figure(
//   placement: none,
//   image("pics/hopfield_stochastic_activation_function.png"),
//   caption: [Probabilidad de activación estocástica en función del campo local $h_i$ para distintos valores de la temperatura $T$.]
// ) <fig:activacion>

== Overlap en función de la temperatura

Analizamos el comportamiento del overlap en función de la temperatura $T$ para el modelo de Hopfield estocástico, considerando una red con $N = 1000$ neuronas y $p = 10$ patrones almacenados ($alpha = 0.01$). Tomando como estado inicial cada patrón $x^mu$, la red se actualiza con la regla de actualización estocástica en comportamiento secuencial 10 veces, y se mide el overlap del patrón con su condición inicial. Este procedimiento se repite para distintas temperaturas $T$ y los resultados se muestran en fig:overlap_stochastic.

// #figure(
//   placement: none,
//   image("pics/hopfield_stochastic_overlap_vs_T_individual.png"),
//   caption: [Overlap de estados $x^mu$ luego de 10 actualizaciones contra su condición inicial en el modelo de Hopfield estocástico, en función de la temperatura del sistema.]
// ) <fig:overlap_stochastic>

Dos conclusiones se pueden hacer acerca de fig:overlap_stochastic. En primera observación se nota que a bajas temperaturas el overlap del modelo estocástico no difiere mucho de los resultados del modelo determinista, esto es correspondiente a que la función de activación sea muy similar a la función escalón, mientras que a altas temperaturas el overlap medio es muy cercano a 0, indicando una evolución de la red casi totalmente aleatoria. 

Al observar el overlap de cada patrón con su estado inicial en la red en función de la temperatura se observa además que a medida que se incrementa la temperatura, la varianza de esta métrica también aumenta, implicando que el comportamiento de la red es más difícil de predecir.

= Conclusiones

Se simuló el modelo de Hopfield tanto en su versión determinista como estocástica, analizando su comportamiento en función del número de neuronas $N$ y el número de patrones almacenados $p$ a través del parámetro $alpha$. Inicialmente se comparó la dinámica de actualización secuencial y paralela en el modelo determinista, concluyendo que la dinámica secuencial siempre converge a un punto fijo, mientras que la dinámica paralela no siempre lo hace. Se observó además que en caso de convergencia ambas dinámicas son equivalentes. 

Profundizando en la dinámica secuencial, se analizó el overlap entre los patrones originales y los puntos fijos a los cuales convergen, observando que para valores bajos de $alpha$ la red es capaz de recuperar los patrones originales con alta probabilidad, mientras que al incrementar $alpha$ aparecen patrones que no son recordados correctamente. 

Finalmente se analizó el modelo de Hopfield estocástico, analizando la función de activación en función de la temperatura y su efecto sobre el comportamiento de la red. A través del overlap con el patrón original luego de 10 iteraciones se concluyó que a bajas temperaturas el modelo estocástico se comporta de manera similar al determinista, mientras que a altas temperaturas la red evoluciona de manera casi aleatoria.
