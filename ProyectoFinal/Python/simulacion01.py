import numpy as np
import dinamica
import matplotlib.pyplot as plt
import os           #Manejo de rutas y creación de carpetas para guardar figuras
from datos import cargar_sujetos_csv
from simulacion_base import simular_rk4_completa, calcular_velocidad_terminal

f_mod = dinamica.modulo_dinamica                                                #Acceso directo al módulo Fortran `modulo_dinamica`

#Paleta de colores para distinguir cada geometria en las graficas
COLOR_ERGUIDA = "#162A54"                                                       #Azul oscuro: postura erguida
COLOR_AERODINAMICA = "#B02A20"                                                  #Rojo: postura aerodinamica / encorvada
COLOR_ESFERICA = "#2E7D32"                                                      #Verde: forma esferica / rodante
COLOR_META = "#C9972C"                                                          #Dorado: linea de referencia de meta

#Reutilizamos el integrador comun
_simular_rk4_completa = simular_rk4_completa

#Reutilizamos la bisección de velocidad terminal de simulacion_base.py
_vterm_biseccion_py = calcular_velocidad_terminal

#------------------------------------------------------------------------------#
#------------- PARTE (8.2): MANTENER CONSTANTES LAS CONDICIONES ----------------
#------------------------------------------------------------------------------#

def ejecutar_simulacion_1():
    """Compara tres geometrias (Cd*A) con parametros controlados"""
    parametros_control = {                                                      #Parametros fijos para aislar el efecto de Cd * A
        "m": 80.0,                                                              #Masa fija [kg]
        "P0": 2600.0,                                                           #Potencia inicial fija [W]
        "Pcp": 1400.0,                                                          #Potencia critica fija [W]
        "W0_prime": 15000.0,                                                    #Reserva inicial de energia [J]
        "tauP": 12.5,                                                           #Constante temporal de fatiga [s]
        "mu": 1.10,                                                             #Coeficiente de fricción estatica [-]
        "w": 0.0,                                                               #Sin viento [m/s]
        "theta": 0.0,                                                           #Angulo del viento [rad]
        "usar_fatiga": True,                                                    #Activa la evolución de fatiga del modelo base
    }

#------------------------------------------------------------------------------#
#---------------- PARTE (8.1): DEFINIR LAS TRES GEOMETRIAS ---------------------
#------------------------------------------------------------------------------#

    geometrias = {                                                              #Casos geometricos a comparar variando Cd0 y A
        "Esferica (Sonic Spin Dash)": {
            "Cd0": 0.47,                                                        #Coeficiente de arrastre esferico base [-]
            "A": 0.24,                                                          #Area frontal base [m^2]
            "color": COLOR_ESFERICA,                                            #Color asignado en los graficos
            "ls": "-",                                                          #Estilo de linea sólida
        },
        "Aerodinamica (Flash / Guepardo)": {
            "Cd0": 0.60,                                                        #Coeficiente de arrastre aerodinamico/encorvado [-]
            "A": 0.45,                                                          #Area frontal base [m^2]
            "color": COLOR_AERODINAMICA,                                        #Color asignado en los graficos
            "ls": "--",                                                         #Estilo de linea a trazos
        },
        "Erguida (Usain Bolt / A-Train)": {
            "Cd0": 1.10,                                                        #Coeficiente de arrastre de postura erguida [-]
            "A": 0.61,                                                          #Area frontal base [m^2]
            "color": COLOR_ERGUIDA,                                             #Color asignado en los graficos
            "ls": "-.",                                                         #Estilo de linea punto y raya
        },
    }

#------------------------------------------------------------------------------#
#---------- PARTE (8.3): EJECUTAR SIMULACIONES Y GENERAR GRAFICAS --------------
#------------------------------------------------------------------------------#

    resultados = {}                                                             #Diccionario para almacenar datos
    print(f"\n{'Geometria':<32} | {'Cd*A [m²]':<9} | {'t_100m [s]':<10} "
        f"| {'v_max [m/s]':<11} | {'v_term [m/s]':<12}"                         #Encabezado de la tabla que compilaremos
    )
    print("------------------------------------------------------------------------------")

    for nombre, geom in geometrias.items():                                     #Recorre cada una de las tres geometrias definidas

        #Copia los parametros fijos y asigna solo la geometria actual (Cd0 y A)
        p_actual = dict(parametros_control)
        p_actual["Cd0"] = geom["Cd0"]                                           #Asigna Cd0 de la geometria actual
        p_actual["A"] = geom["A"]                                               #Asigna area frontal A de la geometria actual
        cd_por_a = float(geom["Cd0"]) * float(geom["A"])                        #Factor de forma efectivo [m^2]

        #Carrera de 100 m con RK4 y paso dt = 0.01 s
        sim_100 = _simular_rk4_completa(p_actual, x_meta=100.0, t_max=60.0, dt=0.01)

        #Simulación extendida (hasta 500 m o 60 s) para observar la aproximación a v_term
        sim_larga = _simular_rk4_completa(p_actual, x_meta=500.0, t_max=60.0, dt=0.02)

        #Velocidad terminal teorica calculada por bisección en Fortran con P = Pcp
        v_term, _, _, conv = _vterm_biseccion_py(
            m=p_actual["m"],                                                    #Masa del sujeto [kg]
            pcp=p_actual["Pcp"],                                                #Potencia critica sostenida [W]
            mu=p_actual["mu"],                                                  #Coeficiente de fricción estatica [-]
            cd0=p_actual["Cd0"],                                                #Coeficiente de arrastre aerodinamico base [-]
            area=p_actual["A"],                                                 #Area frontal proyectada [m^2]
            w=p_actual["w"],                                                    #Magnitud del viento [m/s]
            theta=p_actual["theta"],                                            #Angulo del viento respecto a la pista [rad]
            v_min=0.0,                                                          #Limite inferior de busqueda de velocidad [m/s]
            v_max=150.0,                                                        #Limite superior inicial de busqueda [m/s]
        )

        t_100 = float(sim_100["t_meta"])                                        #Tiempo interpolado de llegada a 100 m [s]
        v_max_100 = float(np.max(sim_100["v"])) if sim_100["n"] > 0 else 0.0    #Velocidad maxima en 100 m [m/s]

        resultados[nombre] = {                                                  #Guarda simulación corta, larga, factor Cd*A y metricas
            "Cd0": geom["Cd0"],                                                 #Coeficiente de arrastre de la geometria evaluada [-]
            "A": geom["A"],                                                     #Area frontal de la geometria evaluada [m^2]
            "Cd_A": cd_por_a,                                                   #Area efectiva de arrastre (Cd0 * A) [m^2]
            "color": geom["color"],                                             #Color asignado para las graficas
            "ls": geom["ls"],                                                   #Estilo de linea asignado para las graficas
            "sim_100": sim_100,                                                 #Diccionario completo de trayectoria en 100 m
            "sim_larga": sim_larga,                                             #Diccionario completo de trayectoria en distancia larga
            "t_100": t_100,                                                     #Tiempo de llegada en 100 m [s]
            "v_max_100": v_max_100,                                             #Velocidad maxima alcanzada en 100 m [m/s]
            "v_term": v_term,                                                   #Velocidad terminal teórica calculada [m/s]
        }

        print(
            f"{nombre:<32} | {cd_por_a:<9.4f} | {t_100:<10.4f} "
            f"| {v_max_100:<11.2f} | {v_term:<12.2f}")

    fig, axes = plt.subplots(2, 2, figsize=(13, 10))                            #Crea figura multipanel de 2x2 subgraficas
    ax_x = axes[0, 0]                                                           #Arriba izquierda: posición vs. tiempo
    ax_v = axes[0, 1]                                                           #Arriba derecha: velocidad vs. tiempo
    ax_a = axes[1, 0]                                                           #Abajo izquierda: aceleración vs. tiempo
    ax_fase = axes[1, 1]                                                        #Abajo derecha: espacio de fases v(x)

    #Posición vs. tiempo en los 100 m
    for nombre, datos in resultados.items():                                    #Grafica x(t) para cada geometria
        sim = datos["sim_100"]                                                  #Toma la simulación de 100 m
        ax_x.plot(
            sim["t"], sim["x"],
            label=f"{nombre} ($C_d A = {datos['Cd_A']:.3f}\\text{{ m}}^2$)",    #Etiqueta con nombre y valor de Cd*A
            color=datos["color"], linestyle=datos["ls"], linewidth=2.0)
        
    ax_x.axhline(100.0, color=COLOR_META, linestyle=":", linewidth=1.3, label="Meta (100 m)") #Linea horizontal en x = 100 m
    ax_x.set_xlabel("Tiempo $t$ [s]")                                           #Etiqueta del eje horizontal
    ax_x.set_ylabel("Posición $x(t)$ [m]")                                      #Etiqueta del eje vertical
    ax_x.set_title("8.a Posición vs. Tiempo (100 m)")                           #Titulo del panel superior izquierdo
    ax_x.legend(loc="upper left")                                               #Muestra la leyenda en la esquina superior izquierda

    #Velocidad vs. tiempo en los 100 m
    for nombre, datos in resultados.items():                                    #Grafica v(t) para cada geometria
        sim = datos["sim_100"]                                                  #Toma la simulación de 100 m
        ax_v.plot(
            sim["t"], sim["v"],
            label=nombre,
            color=datos["color"], linestyle=datos["ls"], linewidth=2.0)

    ax_v.set_xlabel("Tiempo $t$ [s]")                                           #Etiqueta del eje horizontal
    ax_v.set_ylabel("Velocidad $v(t)$ [m/s]")                                   #Etiqueta del eje vertical
    ax_v.set_title("8.b. Velocidad vs. Tiempo (100 m)")                         #Titulo del panel superior derecho
    ax_v.legend(loc="lower right")                                              #Muestra la leyenda en la esquina inferior derecha

    #Aceleración vs. tiempo en los 100 m
    for nombre, datos in resultados.items():                                    #Grafica a(t) para cada geometria
        sim = datos["sim_100"]                                                  #Toma la simulación de 100 m
        ax_a.plot(
            sim["t"], sim["a"],
            label=nombre,
            color=datos["color"], linestyle=datos["ls"], linewidth=2.0)
        
    ax_a.axhline(0.0, color="black", linewidth=0.8)                             #Linea de referencia cero para la aceleración
    ax_a.set_xlabel("Tiempo $t$ [s]")                                           #Etiqueta del eje horizontal
    ax_a.set_ylabel("Aceleración $a(t)$ [m/s²]")                                #Etiqueta del eje vertical
    ax_a.set_title("8.c. Aceleración vs. Tiempo (100 m)")                       #Titulo del panel inferior izquierdo
    ax_a.legend(loc="upper right")                                              #Muestra la leyenda en la esquina superior derecha

    #Espacio de fases v(x) extendida y velocidad terminal teorica
    for nombre, datos in resultados.items():                                    #Grafica v(x) y asintota terminal para cada geometria
        sim_l = datos["sim_larga"]                                              #Toma la trayectoria extendida
        ax_fase.plot(
            sim_l["x"], sim_l["v"],
            label=f"{nombre} ($v_{{\\mathrm{{term}}}}={datos['v_term']:.1f}\\text{{ m/s}}$)", #Etiqueta con v_term teórica
            color=datos["color"], linestyle=datos["ls"], linewidth=2.0)
        
        #Linea punteada horizontal en la velocidad terminal calculada por la bisección
        ax_fase.axhline(datos["v_term"], color=datos["color"], linestyle=":", alpha=0.65)

    ax_fase.set_xlabel("Posición $x$ [m]")                                      #Etiqueta del eje horizontal
    ax_fase.set_ylabel("Velocidad $v(x)$ [m/s]")                                #Etiqueta del eje vertical
    ax_fase.set_title("8.d. Espacio de Fases $v(x)$ y Velocidad Terminal")      #Titulo del panel inferior derecho
    ax_fase.legend(loc="lower right")                                           #Muestra la leyenda en la esquina inferior derecha
    plt.grid()
    plt.tight_layout()                                                          #Ajusta margenes y espaciados entre subgraficas
    plt.grid()

    #Crea la carpeta "figuras" y guarda el resultado
    os.makedirs("figuras", exist_ok=True)                                       #Crea la carpeta si no existe
    ruta_fig = os.path.join("figuras", "simulacion1_forma.png")                 #Ruta completa del archivo de imagen de salida
    plt.savefig(ruta_fig, dpi=200, bbox_inches="tight")                         #Guarda la figura a 200 DPI recortando bordes extra
    plt.show()                                                                  #Muestra la figura en pantalla

    #Retorna el diccionario con todos los resultados
    return resultados

#Ejecuta la simulación solo si este archivo se corre directamente (evita que se ejecute al importarlo)
if __name__ == "__main__":
    ejecutar_simulacion_1()                                                     #Llama a la función principal de la Simulación
