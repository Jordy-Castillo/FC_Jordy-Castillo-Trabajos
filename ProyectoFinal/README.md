# Caracterización Dinamica y Aerodinamica de Corredores Reales y Ficticios: Efecto de Geometria y Viento en Velocidades Terrestres

**Proyecto final — Física Computacional (106018C)**  
**Universidad del Valle — Semestre 2026-II**  
* **Lenguaje:** Fortran & Python
* **Estudiante:** Jordy Castillo Jordan
* **Fecha:** 10/12/2026

---

## Descripción
¿Hasta qué punto puede correr un ser humano, un animal o un personaje ficticio?, ¿Cuál es el personaje ficticio mas veloz?, ¿Qué factores físicos determinan su velocidad máxima y qué condiciones serían necesarias para alcanzar la velocidad del sonido sobre la superficie terrestre?

Este proyecto desarrolla un modelo para estudiar la dinámica y la aerodinámica de 12 corredores reales y ficticios, considerando factores que limitan su movimiento, como la potencia de propulsión, la resistencia aerodinámica, la geometría corporal, la fricción con el suelo, la fatiga o las condiciones del viento.

A diferencia de una aproximación simplificada de partícula puntual como se ve en internet, el modelo considera la interacción entre el corredor y el aire mediante la velocidad relativa del viento, un coeficiente de arrastre dependiente del número de Mach y un área frontal asociada a la geometría y postura de cada sujeto, con la finalidad de agregar condiciones mas realistas. Asimismo, se incorpora un modelo de potencia crítica y reserva de energía que representa la disminución progresiva de la potencia disponible por fatiga. La fuerza de propulsión también está limitada por la fricción con el suelo.

En el núcleo numérico se implementa mediante Fortran y se conecta con Python mediante F2PY. Por otro lado, Python se utiliza para la preparación y gestión de datos, calibración de parámetros, ejecución de simulaciones, análisis de resultados, generación de tablas y visualizaciones, y la verificación.

El proyecto está organizado en 13 fases, que integran el desarrollo del modelo físico, los métodos numéricos y el análisis computacional que se necesita para resolver las preguntas centrales del proyecto.

---
## Pregunta central

¿Cómo influyen la geometría corporal (*C*<sub>d</sub> · *A*), el viento (magnitud (*w*) y dirección (*θ*)) y la fatiga (pérdida progresiva de potencia) en el tiempo de recorrido, la aceleración y la velocidad terminal de corredores reales y ficticios? ¿Qué potencia teórica mínima (*P*<sub>crit</sub>) y qué coeficiente de fricción mínimo (*μ*<sub>crit</sub>) requiere cada sujeto para superar la barrera del sonido sobre la superficie terrestre?



---

## Sujetos estudiados

Se consideran 12 sujetos, agrupados según su naturaleza y geometría, siendo 4 reales y 8 ficticios.


| Sujeto | Categoría | Versión | Fuentes |
| :--- | :--- | :--- | :--- |
| Usain Bolt | Real (Humano) | Berlín 2009 | <ul><li> World Athletics, *Usain Bolt — Athlete Profile*, [https://worldathletics.org/athletes/jamaica/usain-bolt-14201847](https://worldathletics.org/athletes/jamaica/usain-bolt-14201847)</li><li>U. U. Bolt, *Athlete — Official Biography*, [https://usainbolt.com/athlete/](https://usainbolt.com/athlete/)</li></ul> |
| Florence Joyner | Real (Humano) | Indianapolis 1988 | <ul><li>World Athletics, *Florence Griffith-Joyner — Athlete Profile*, [https://worldathletics.org/athletes/united-states/florence-griffith-joyner-14359548](https://worldathletics.org/athletes/united-states/florence-griffith-joyner-14359548)</li><li>International Olympic Committee, *Florence Griffith-Joyner*, [https://www.olympics.com/en/athletes/florence-griffith-joyner](https://www.olympics.com/en/athletes/florence-griffith-joyner)</li><li>Wikipedia Contributors, *Florence Griffith Joyner*, in *Wikipedia, The Free Encyclopedia*, [https://en.wikipedia.org/wiki/Florence_Griffith_Joyner](https://en.wikipedia.org/wiki/Florence_Griffith_Joyner)</li></ul>|
| Guepardo | Real (Animal) | *Acinonyx jubatus* | <ul><li>A. M. Wilson, J. C. Lowe, K. Roskilly, P. E. Hudson, K. A. Golabek, and J. W. McNutt, *Locomotion dynamics of hunting in wild cheetahs*, Nature **498**, 185 (2013), [https://www.nature.com/articles/nature12295](https://www.nature.com/articles/nature12295)</li><li>A. M. Wilson, J. C. Lowe, K. Roskilly, P. E. Hudson, K. A. Golabek, and J. W. McNutt, *Locomotion dynamics of hunting in wild cheetahs* [PMID: 23765495], Nature **498**, 185 (2013), [https://pubmed.ncbi.nlm.nih.gov/23765495/](https://pubmed.ncbi.nlm.nih.gov/23765495/)</li></ul> | 
| Berrendo | Real (Animal) | Antilocapra Americana | <ul><li> S. L. Lindstedt, J. F. Hokanson, D. J. Wells, S. D. Swain, H. Hoppeler, and V. Navarro, *Running energetics in the pronghorn antelope* [PMID: 1944533], Nature **353**, 748 (1991), [https://pubmed.ncbi.nlm.nih.gov/1944533/](https://pubmed.ncbi.nlm.nih.gov/1944533/) </li><li> A-Z Animals Editorial Team, *Pronghorn (Antilocapra americana)*, [https://a-z-animals.com/animals/pronghorn/](https://a-z-animals.com/animals/pronghorn/)</li></ul>
| Flash | Ficticio (Comics) | Barry Allen (1956) | <ul><li> DC Database Contributors, *Flash (Barry Allen)*, in *DC Database (Fandom)*, [https://dc.fandom.com/wiki/Flash_(Barry_Allen)](https://dc.fandom.com/wiki/Flash_(Barry_Allen))</li><li> Superhero Database, *Barry Allen (The Flash)*, [https://www.superherodb.com/flash/10-18957/](https://www.superherodb.com/flash/10-18957/)
| Sonic | Ficticio (Videojuegos) | Sonic Unleashed (2008) | <ul><li> Sonic Wiki Zone Contributors, *Sonic the Hedgehog*, in *Sonic Wiki Zone (Fandom)*, [https://sonic.fandom.com/wiki/Sonic_the_Hedgehog](https://sonic.fandom.com/wiki/Sonic_the_Hedgehog)
| Dash Parr | Ficticio (Cine) | Los Increibles (2004) | <ul><li> Pixar Wiki Contributors, *Dash Parr*, in *Pixar Wiki (Fandom)*, [https://pixar.fandom.com/wiki/Dash_Parr](https://pixar.fandom.com/wiki/Dash_Parr)</li><li> The Incredibles Wiki Contributors, *Dash Parr*, in *The Incredibles Wiki (Fandom)*, [https://the-incredibles.fandom.com/wiki/Dash_Parr](https://the-incredibles.fandom.com/wiki/Dash_Parr)
| Chuck | Ficticio (Videojuegos) | Angry Birds: La pelicula (2016) | <ul><li> Angry Birds Wiki Contributors, *Chuck (Movie)*, in *Angry Birds Wiki (Fandom)*, [https://angrybirds.fandom.com/wiki/Chuck_(Movie)](https://angrybirds.fandom.com/wiki/Chuck_(Movie))</li><li> Angry Birds Wiki Contributors, *Chuck*, in *Angry Birds Wiki (Fandom)*, [https://angrybirds.fandom.com/wiki/Chuck](https://angrybirds.fandom.com/wiki/Chuck)
| Quicksilver | Ficticio (Comics) | Pietro Maximoff (1964) | <ul><li> Marvel Database Contributors, *Pietro Maximoff (Earth-616)*, in *Marvel Database (Fandom)*, [https://marvel.fandom.com/wiki/Pietro_Maximoff_(Earth-616)](https://marvel.fandom.com/wiki/Pietro_Maximoff_(Earth-616))
| A-Train | Ficticio (Comics)| Reggie Franklin (2006) | <ul><li> The Boys Wiki Contributors, *A-Train*, in *The Boys Wiki (Fandom)*, [https://the-boys.fandom.com/wiki/A-Train](https://the-boys.fandom.com/wiki/A-Train) </li><li> Colaboradores de The Boys Wiki, *Reggie Franklin / A-Train*, en *The Boys Wiki en Español (Fandom)*, [https://the-boys.fandom.com/es/wiki/Reggie_Franklin/A-Train](https://the-boys.fandom.com/es/wiki/Reggie_Franklin/A-Train)
| XLR8 | Ficticio (Animación) | Kineceleran (2005) | <ul><li> Ben 10 Wiki Contributors, *XLR8 (Classic)*, in *Ben 10 Wiki (Fandom)*, [https://ben10.fandom.com/wiki/XLR8_(Classic)](https://ben10.fandom.com/wiki/XLR8_(Classic))
| Correcaminos | Ficticion (Animación) | Looney Tunes (1949) | <ul><li> Looney Tunes Wiki Contributors, *Road Runner*, in *Looney Tunes Wiki (Fandom)*, [https://looneytunes.fandom.com/wiki/Road_Runner](https://looneytunes.fandom.com/wiki/Road_Runner)  </li><li>Heroes Wiki Contributors, *Road Runner*, in *Heroes Wiki (Fandom)*, [https://hero.fandom.com/wiki/Road_Runner](https://hero.fandom.com/wiki/Road_Runner)

Los parámetros de cada sujeto se organizan en un archivo CSV, incluyendo masa, estatura o longitud, coeficiente de arrastre, área frontal, potencia, fricción, velocidad canónica y referencias de los datos utilizados. Para los sujetos reales se considera el modelo de fatiga y se calibran parámetros a partir de marcas y datos de rendimiento. Para los sujetos ficticios se utilizan valores de referencia asociados a la versión seleccionada de cada personaje y se estudian escenarios de sensibilidad cuando corresponde.

---

## Organización del proyecto

El desarrollo está dividido en trece fases consecutivas. Las primeras establecen los datos y el núcleo numérico, las siguientes integran las rutinas de Fortran con Python y aplican el modelo a diferentes escenarios físicos. Finalmente, se estudia la convergencia y se verifica el funcionamiento del código.

| Fase | Nombre | Objetivo |
|---|---|---|
| **01** | Preparación de datos | Recopila, organiza y valida los parámetros físicos de los 12 sujetos. Se establecen las cuatro geometrías consideradas y se calculan las áreas frontales mediante las relaciones geométricas correspondientes. |
| **02** | Construcción del módulo en Fortran | Crear el módulo `modulo_dinamica`, declara las constantes físicas e implementa las funciones fundamentales de corrección de Mach, potencia, fatiga, propulsión, resistencia aerodinámica y aceleración. |
| **03** | Sistema de ecuaciones diferenciales | Construye la función que reúne las ecuaciones del movimiento, acoplando posición, velocidad y reserva de energía en un único sistema de EDOs. |
| **04** | Métodos de integración Euler y RK4 | Implementa los métodos de Euler explícito y Runge-Kutta de cuarto orden (RK4), junto con la rutina general de integración de trayectorias. |
| **05** | Bisección e interpolación | Implementa la búsqueda de raíces mediante bisección para calcular velocidades terminales y calibrar parámetros. También se incorpora la interpolación del instante de llegada a una distancia determinada. |
| **06** | Integración Fortran-Python mediante F2PY | Preprocesa y compila el módulo Fortran para convertirlo en una extensión utilizable desde Python. Se comprueba la comunicación entre ambos lenguajes y la disponibilidad de las rutinas. |
| **07** | Calibración de los cuatro sujetos reales | Ajusta los parámetros de potencia de los sujetos reales mediante los datos de rendimiento seleccionados, incorporando el modelo de fatiga. |
| **08** | Simulación 1: efecto de la forma y postura | Compara cómo el factor de forma (*C*<sub>d</sub> · *A*) modifica las trayectorias, velocidades y aceleraciones. |
| **09** | Simulación 2: efecto del viento | Evalua el desempeño de los sujetos bajo diferentes condiciones de viento; a favor, en contra y cruzado. Se analiza su efecto sobre la resistencia, la velocidad terminal y los tiempos de recorrido. |
| **10** | Simulación 3: efecto de la fatiga | Compara escenarios con y sin fatiga, estudia la disminución de potencia y la reserva de energía, y analiza cómo cambia el rendimiento en diferentes distancias seleccionadas. |
| **11** | Simulación 4: potencia supersónica y Mach 1 | Determina la potencia crítica y la fricción mínima necesarias para sostener la velocidad del sonido. Se estudia la diferencia entre el límite impuesto por potencia y el límite impuesto por tracción. |
| **12** | Análisis de convergencia numérica | Compara Euler y RK4 al variar el paso temporal (*Δt*), estudia los errores frente a soluciones analíticas y mide por separado el orden efectivo de RK4 cuando se cruza el cambio de régimen de tracción a potencia. |
| **13** | Sistema de verificación PASS/FAIL | Ejecuta pruebas automatizadas para comprobar las soluciones analíticas, la velocidad terminal, la convergencia, la fatiga, el balance de energía, el viento, la calibración de los sujetos reales y los umbrales de Mach 1. |

---

## Estructura del repositorio

La organización del repositorio esta dada por la siguiente estructura:

```text
ProyectoFinal/
│
├── README.md
├── FC_ProyectoFinal_JordyCastillo.ipynb
├── modulo_dinamica.f90
│
├── Datos/
│   ├── analisis_convergencia.csv
│   ├── simulacion02_72_escenarios.csv
│   ├── simulacion03_fatiga_comparacion.csv
│   ├── simulacion03_ficticios_fatiga_humana.csv
│   ├── simulacion04_mach1_resultados.csv
│   └── sujetos_parametros.csv
│
├── Figuras/
│   ├── convergencia_loglog.png
│   ├── simulacion1_forma.png
│   ├── simulacion2_viento.png
│   ├── simulacion3_fatiga.png
│   ├── simulacion3_ficticios_fatiga_humana.png
│   └── simulacion4_mach1.png
│
├── Informe/
│   ├── FC_ProyectoFinal_JordyCastillo_Informe
│   └── Informe.txt
│
├── Modulo Compilado con F2PY/
│   ├── dinamica.cpython-313-x86_64-linux-gnu.so
│   └── modulo_dinamica_f2py.f90
│
└── Python/
    ├── analisis_convergencia.py
    ├── calibracion.py
    ├── datos.py
    ├── simulacion_base.py
    ├── simulacion01.py
    ├── simulacion02.py
    ├── simulacion03.py
    └── simulacion04.py
```


### Descripción de los archivos

| Archivo | Función |
|---|---|
| `README.md` | Documentación general del proyecto, su modelo y sus instrucciones de ejecución. |
| `FC_ProyectoFinal_JordyCastillo.ipynb` | Notebook principal que contiene las trece fases y el desarrollo completo. |
| `sujetos_parametros.csv` | Archivo con los parámetros físicos de los doce sujetos estudiados. |
| `modulo_dinamica.f90` | Código fuente original del módulo numérico escrito en Fortran. |
| `modulo_dinamica_f2py.f90` | Versión preprocesada del código Fortran para facilitar su compilación mediante F2PY. |
| `dinamica.cpython-313-x86_64-linux-gnu.so` | Extensión compilada que permite importar y utilizar el módulo Fortran desde Python. |
| `datos.py` | Centraliza la lectura, conversión y validación de los parámetros del archivo CSV. |
| `simulacion_base.py` | Reúne las funciones comunes de simulación RK4 y cálculo de velocidad terminal, evitando duplicar procedimientos. |
| `calibracion.py` | Contiene los procedimientos para calibrar los parámetros de los cuatro sujetos reales. |
| `simulacion01.py` | Funciones y procedimientos correspondientes al análisis del efecto de la forma y postura. |
| `simulacion1_forma.png` | Presenta los resultados de la Simulación 1 comparando tres geometrías (esférica, aerodinámica y erguida) bajo parámetros controlados, mediante gráficas de posición *x*(*t*), velocidad *v*(*t*), aceleración *a*(*t*) en 100 m y el espacio de fases *v*(*x*) con su velocidad terminal hasta 500 m.
| `simulacion02.py` | Funciones y procedimientos correspondientes al análisis del viento. |
| `simulacion02_72_escenarios.csv` | Registra las métricas (tiempo de llegada, velocidad máxima, aceleración máxima, velocidad terminal y cruce de meta) de las 72 simulaciones de la Simulación 2 (12 sujetos × 2 distancias × 3 escenarios de viento).
| `simulacion2_viento.png` | Resume el impacto del viento en carreras de 100 m (Simulación 2), mostrando el tiempo de llegada sin viento de los 12 sujetos, la comparación entre viento a favor, nulo y en contra, y la variación de *t*<sub>100</sub>(*θ*) y *v*<sub>term</sub>(*θ*) según el ángulo del viento *θ*.
| `simulacion03.py` | Funciones y procedimientos correspondientes al análisis de la fatiga. |
| `simulacion03_fatiga_comparacion.csv` | Contiene la comparación entre el Caso A (sin fatiga) y el Caso B (con fatiga en reales y canónico en ficticios) en 100, 200, 400 y 1000 m, incluyendo diferencias absolutas, incrementos porcentuales y velocidades.
| `simulacion03_ficticios_fatiga_humana.csv` | Recopila los resultados del experimento de la Fase 10.5 para personajes ficticios en {100, 200, 400, 1000} m, contrastando tiempos y velocidades máximas entre su estado canónico y la fisiología humana promedio.
| `simulacion3_fatiga.png` | Ilustra el efecto de la fatiga en los 4 corredores reales (Simulación 3), graficando la potencia *P*(*t*), la fracción de reserva energética consumida *Φ*(*t*) y la fuerza perdida por fatiga *F*<sub>fat</sub>(*x*) en 400 m, junto con el incremento porcentual del tiempo de llegada en 100, 200, 400 y 1000 m.
| `simulacion3_ficticios_fatiga_humana.png` | Compara en 100 m el desempeño canónico (sin fatiga) de los personajes ficticios frente a un escenario hipotético con fatiga humana promedio (*f*<sub>∞</sub> = 0.53, *W'*<sub>0</sub> = 15 kJ), contrastando sus tiempos de llegada *t*<sub>100</sub> y velocidades máximas *v*<sub>máx</sub>.
| `simulacion04.py` | Funciones y procedimientos correspondientes al análisis de potencia supersónica y Mach 1. |
| `simulacion4_mach1_resultados.csv` | Presenta los parámetros y resultados para alcanzar Mach 1 en los 12 sujetos, incluyendo potencia crítica (analítica y por bisección), *μ*<sub>crit</sub>, velocidad máxima por tracción e indicadores de si superan Mach 1 o requieren propulsión adicional.
| `simulacion4_mach1.png` | Visualiza los umbrales físicos para sostener Mach 1 (343 m/s) en la Simulación 4; potencia crítica analítica, comparación entre fricción base (*μ*) y crítica (*μ*<sub>crit</sub>), velocidades canónicas frente al límite por tracción en ficticios, y validación de la potencia crítica analítica contra el método de bisección.
| `analisis_convergencia.py` | Procedimientos para comparar los métodos numéricos y analizar sus errores y órdenes de convergencia. |
| `analisis_convergencia.csv` | Almacena los errores absolutos en velocidad y posición (*E*<sub>v</sub> y *E*<sub>x</sub>) de los 12 sujetos para distintos pasos temporales (Δ*t* ∈ {0.1, 0.05, 0.025, 0.0125} s) usando Euler y RK4 en los Casos 1 y 2.
| `convergencia_loglog.png` | Muestra en escala log-log el error absoluto en velocidad *E*<sub>v</sub>(Δ*t*) frente al paso temporal Δ*t* para los 12 sujetos, permitiendo verificar el orden de convergencia de los métodos Euler y RK4 en el Caso 1 (sin resistencia) y el Caso 2 (arrastre cuadrático).
| `FC_ProyectoFinal_JordyCastillo_Informe` | Informe cientifico del proyecto.
| `Informe.txt` | Archivo del tipo .txt del codigo LaTeX utilizado para la elaboración del informe cientifico.
---

## Verificación automatizada

La fase 13 contiene un sistema de pruebas automatizadas que imprime un resultado `PASS` o `FAIL` para cada caso evaluado.

Se contemplan los nueve casos de verificación establecidos en el enunciado:

1. **Movimiento sin resistencia aerodinámica:** comparación con la solución analítica de aceleración constante.
2. **Arrastre cuadrático:** comparación de la posición y velocidad con las soluciones analíticas hiperbólicas.
3. **Velocidad terminal:** comparación de la integración RK4 con la raíz obtenida mediante bisección.
4. **Orden de convergencia:** comprobación del comportamiento de Euler y RK4 al reducir el paso temporal, incluyendo el cambio de régimen de propulsión.
5. **Modelo de fatiga:** verificación de la reserva energética, la potencia instantánea y su evolución temporal.
6. **Balance de energía:** comparación del trabajo neto con la variación de energía cinética.
7. **Consistencia del viento:** comprobación de los efectos del viento favorable, contrario y cruzado, además del límite de fuerza lateral.
8. **Calibración de sujetos reales:** comprobación de la reproducción de los objetivos utilizados para calibrar los cuatro sujetos reales.
9. **Umbral de Mach 1:** comprobación de la potencia y fricción críticas necesarias para alcanzar la velocidad del sonido.

---

## Resultados y análisis

El proyecto permite estudiar diferentes aspectos del movimiento terrestre mediante simulaciones y comparaciones cuantitativas:

- Trayectorias de posición, velocidad y aceleración.
- Comparación del efecto de la geometría y la postura corporal.
- Influencia de la magnitud y dirección del viento.
- Evolución de la potencia y de la reserva energética.
- Diferencias entre escenarios con y sin fatiga.
- Velocidades terminales y tiempos de recorrido.
- Potencia crítica y coeficiente de fricción necesarios para alcanzar Mach 1.
- Errores numéricos y órdenes de convergencia de Euler y RK4.

---

## Referencias

1. Hill, A. V. The air-resistance to a runner. *Proceedings of the Royal Society of London. Series B*, **102**, 380–385 (1928). DOI: [10.1098/rspb.1928.0012](https://doi.org/10.1098/rspb.1928.0012)
2. Keller, J. B. A theory of competitive running. *Physics Today*, **26**, 43–47 (1973). DOI: [10.1063/1.3128231](https://doi.org/10.1063/1.3128231)
3. Pugh, L. G. C. E. The influence of wind resistance in running and walking and the mechanical efficiency of work against horizontal or vertical forces. *The Journal of Physiology*, **213**, 255–276 (1971). DOI: [10.1113/jphysiol.1971.sp009381](https://doi.org/10.1113/jphysiol.1971.sp009381)
4. Mureika, J. R. A realistic quasi-physical model of the 100 m dash. *Canadian Journal of Physics*, **79**, 697–713 (2001). DOI: [10.1139/cjp-79-4-697](https://doi.org/10.1139/cjp-79-4-697)
5. Wilson, A. M., Lowe, J. C., Roskilly, K., Hudson, P. E., Golabek, K. A., & McNutt, J. W. Locomotion dynamics of hunting in wild cheetahs. *Nature*, **498**, 185–189 (2013). DOI: [10.1038/nature12295](https://doi.org/10.1038/nature12295)
6. Lindstedt, S. L., Hokanson, J. F., Wells, D. J., Swain, S. D., Hoppeler, H., & Navarro, V. Running energetics in the pronghorn antelope. *Nature*, **353**, 748–750 (1991). DOI: [10.1038/353748a0](https://doi.org/10.1038/353748a0)
7. Monod, H., & Scherrer, J. The work capacity of a synergic muscular group. *Ergonomics*, **8**, 329–338 (1965). DOI: [10.1080/00140136508930810](https://doi.org/10.1080/00140136508930810)
8. Morton, R. H. The critical power and related whole-body bioenergetic models. *European Journal of Applied Physiology*, **96**, 339–354 (2006). DOI: [10.1007/s00421-005-0088-2](https://doi.org/10.1007/s00421-005-0088-2)
9. Skiba, P. F., Chidnok, W., Vanhatalo, A., & Jones, A. M. Modeling the expenditure and reconstitution of work capacity above critical power. *Medicine & Science in Sports & Exercise*, **44**, 1526–1532 (2012). DOI: [10.1249/MSS.0b013e3182517a80](https://doi.org/10.1249/MSS.0b013e3182517a80)
10. Dapena, J., & Feltner, M. E. Effects of wind and altitude on the times of 100-meter sprint races. *International Journal of Sport Biomechanics*, **3**, 6–39 (1987). DOI: [10.1123/ijsb.3.1.6](https://doi.org/10.1123/ijsb.3.1.6)
11. Du Bois, D., & Du Bois, E. F. A formula to estimate the approximate surface area if height and weight be known. *Archives of Internal Medicine*, **17**, 863–871 (1916).
12. Meeh, K. Oberflächenmessungen des menschlichen Körpers. *Zeitschrift für Biologie*, **15**, 425–485 (1879).
13. Anderson, J. D. *Fundamentals of Aerodynamics*. 6th ed., McGraw-Hill Education (2017).
14. Press, W. H., Teukolsky, S. A., Vetterling, W. T., & Flannery, B. P. *Numerical Recipes: The Art of Scientific Computing*. 3rd ed., Cambridge University Press (2007).
15. Press, W. H., Teukolsky, S. A., Vetterling, W. T., & Flannery, B. P. *Numerical Recipes in Fortran 90: The Art of Parallel Scientific Computing*. 2nd ed., Cambridge University Press (1996).
16. Landau, R. H., Páez, M. J., & Bordeianu, C. C. *Computational Physics: Problem Solving with Python*. 4th ed., Wiley-VCH (2024).
17. Heath, M. T. *Scientific Computing: An Introductory Survey*. Revised 2nd ed., SIAM (2018). DOI: [10.1137/1.9781611975581](https://doi.org/10.1137/1.9781611975581)
18. Scherer, P. O. J. *Computational Physics I: Numerical Methods*. 4th ed., Springer (2026).
19. Hoerner, S. F. *Fluid-Dynamic Drag: Practical Information on Aerodynamic Drag and Hydrodynamic Resistance*. Hoerner Fluid Dynamics (1965).
20. Chapman, S. J. *Fortran for Scientists and Engineers*. 4th ed., McGraw-Hill Education (2018).
