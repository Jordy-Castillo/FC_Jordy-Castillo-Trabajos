import os                                                                       #Manejo de rutas y creación de carpetas para salidas
import numpy as np
import pandas as pd                                                             #Lectura del CSV base y exportación de resultados
import matplotlib.pyplot as plt
import dinamica 
from datos import cargar_sujetos_csv
from simulacion_base import simular_rk4_completa, calcular_velocidad_terminal

f_mod = dinamica.modulo_dinamica                                                #Acceso directo a "modulo_dinamica" en Fortran
RHO_AIRE = float(f_mod.rho)                                                     #Densidad estandar del aire a nivel del mar [kg/m^3]
G_GRAVEDAD = float(f_mod.g)                                                     #Aceleración de la gravedad [m/s^2]

#Paleta de colores
COLOR_NULO = "#162A54"                                                          #Azul oscuro: sin viento / referencia
COLOR_FAVOR = "#2E7D32"                                                         #Verde: viento a favor
COLOR_CONTRA = "#B02A20"                                                        #Rojo: viento en contra
COLOR_CRUZADO = "#C9972C"                                                       #Dorado: viento cruzado / referencia angular

#Configuración estetica de Matplotlib
plt.rcParams.update({
    "font.size": 11,                                                            #Tamaño base de fuente en el grafico
    "axes.labelsize": 12,                                                       #Tamaño de etiquetas de ejes X y Y
    "axes.titlesize": 13,                                                       #Tamaño del titulo de cada subgrafica
    "xtick.labelsize": 10,                                                      #Tamaño de marcas numericas/etiquetas del eje X
    "ytick.labelsize": 10,                                                      #Tamaño de marcas numericas del eje Y
    "legend.fontsize": 9.5,                                                     #Tamaño de letra en las leyendas
    "figure.dpi": 200,                                                          #Resolución por defecto de las figuras (DPI)
    "axes.grid": True,                                                          #Activa la cuadricula en los ejes por defecto
    "grid.alpha": 0.3,                                                          #Transparencia de la cuadricula
})

#Funciones comunes del proyecto
_simular_rk4_completa = simular_rk4_completa
_vterm_biseccion_py = calcular_velocidad_terminal

def evaluar_viento_cruzado(parametros_sujeto, w_const=5.0, n_angulos=37, x_meta=100.0):
    """Calcula velocidad relativa vectorial, arrastre transversal y fricción lateral maxima"""
    angulos_rad = np.linspace(0.0, np.pi, int(n_angulos))                       #Barrido angular de 0 a pi rad
    angulos_deg = np.degrees(angulos_rad)                                       #Conversión a grados para visualización

    m = float(parametros_sujeto["m"])                                           #Masa del corredor [kg]
    cd0 = float(parametros_sujeto["Cd0"])                                       #Coeficiente de arrastre [-]
    area = float(parametros_sujeto["A"])                                        #Area frontal [m^2]
    mu = float(parametros_sujeto["mu"])                                         #Coeficiente de fricción estatica [-]
    f_fric_max = mu * m * G_GRAVEDAD                                            #Limite maximo de fuerza de fricción en el suelo [N]

    tiempos_meta = []                                                           #Almacena t_meta para cada angulo theta
    vterms = []                                                                 #Almacena v_term para cada angulo theta
    v_rel_max_arr = []                                                          #Magnitud maxima de velocidad relativa |v_rel| [m/s]
    f_lat_max_arr = []                                                          #Fuerza aerodinamica transversal maxima |F_res,y| [N]
    cumple_fric_lateral = []                                                    #Verifica |F_res,y| <= mu * m * g

    for theta_i in angulos_rad:                                                 #Evalua cada dirección del viento en [0, pi]
        p_ang = dict(parametros_sujeto)                                         #Copia parametros del sujeto
        p_ang["w"] = float(w_const)                                             #Fija magnitud constante del viento [m/s]
        p_ang["theta"] = float(theta_i)                                         #Asigna angulo actual theta [rad]

        sim_i = _simular_rk4_completa(p_ang, x_meta=x_meta, t_max=120.0, dt=0.01)  #Simula trayectoria para el angulo theta_i
        vterm_i, _, _, _ = _vterm_biseccion_py(                                    #Calcula velocidad terminal para el angulo theta_i
            m=m, pcp=p_ang["Pcp"], mu=mu, cd0=cd0, area=area,
            w=w_const, theta=theta_i)

        v_tray = sim_i["v"]                                                     #Velocidad longitudinal instantanea [m/s]

        #calculamos la fuerza lateral con la funcion Fortran de la integracion de trayectoria
        f_res_y = np.zeros_like(v_tray)                                         #Inicializa arreglo de fuerza aerodinamica lateral [N]
        mag_v_rel = np.zeros_like(v_tray)                                       #Inicializa arreglo de magnitud de velocidad relativa [m/s]

        for j, v_actual in enumerate(v_tray):                                   #Recorre cada paso temporal de la trayectoria simulada
          
          #componentes de la velocidad relativa del aire
          v_rel_x = (float(v_actual)-w_const*np.cos(theta_i))                   #Componente longitudinal de velocidad relativa [m/s]
          v_rel_y = -w_const*np.sin(theta_i)                                    #Componente transversal de velocidad relativa [m/s]
          mag_v_rel[j] = np.sqrt(v_rel_x**2 + v_rel_y**2)                       #Magnitud total del vector velocidad relativa [m/s]

          #fuerzas aerodinamicas calculadas en fortran
          f_res_x, f_res_y[j] = f_mod.fuerza_resistencia(
              float(v_actual),                                                  #Velocidad instantanea del corredor [m/s]
              float(w_const),                                                   #Magnitud constante del viento [m/s]
              float(theta_i),                                                   #Angulo de incidencia del viento [rad]
              float(cd0),                                                       #Coeficiente de arrastre base [-]
              float(area),                                                      #Area frontal proyectada [m^2]
          )

        f_lat_max = float(np.max(np.abs(f_res_y))) if len(f_res_y) > 0 else 0.0 #Pico de fuerza lateral en magnitud [N]

        tiempos_meta.append(float(sim_i["t_meta"]))                             #Registra tiempo de llegada en este angulo [s]
        vterms.append(float(vterm_i))                                           #Registra velocidad terminal en este angulo [m/s]
        v_rel_max_arr.append(float(np.max(mag_v_rel)) if len(mag_v_rel) > 0 else 0.0)  #Registra |v_rel| maxima [m/s]
        f_lat_max_arr.append(f_lat_max)                                         #Registra fuerza lateral maxima [N]
        cumple_fric_lateral.append(bool(f_lat_max <= f_fric_max))               #Evalua si la fricción lateral soporta la fuerza transversal

    return {                                                                    #Retorna arreglos de resultados en función del angulo
        "theta_rad": angulos_rad,                                               #Angulos evaluados en radianes
        "theta_deg": angulos_deg,                                               #Angulos evaluados en grados
        "w_const": float(w_const),                                              #Magnitud constante del viento [m/s]
        "t_meta": np.array(tiempos_meta, dtype=np.float64),                     #Tiempos de llegada por angulo [s]
        "v_term": np.array(vterms, dtype=np.float64),                           #Velocidades terminales por angulo [m/s]
        "v_rel_max": np.array(v_rel_max_arr, dtype=np.float64),                 #Velocidad relativa maxima por angulo [m/s]
        "f_lat_max": np.array(f_lat_max_arr, dtype=np.float64),                 #Fuerza lateral maxima por angulo [N]
        "f_fric_max": float(f_fric_max),                                        #Fricción lateral maxima disponible [N]
        "cumple_fric_lateral": np.array(cumple_fric_lateral, dtype=bool),       #Cumplimiento del limite lateral por angulo
    }

def ejecutar_simulacion_2(ruta_csv="/content/sujetos_parametros.csv"):
    """Ejecuta toda la simulación 2 (72 escenarios + viento cruzado + 4 graficas)"""
    sujetos = cargar_sujetos_csv(ruta_csv)                               #Carga los corredores desde el CSV de la Fase 1

    distancias = [100.0, 1000.0]                                                #Distancias de carrera evaluadas [m]
    escenarios = {                                                              #Configuración de viento (w, theta) y estilo grafico
        "Sin viento": {"w": 0.0, "theta": 0.0, "color": COLOR_NULO, "ls": "-"}, #Escenario sin viento
        "A favor": {"w": 5.0, "theta": 0.0, "color": COLOR_FAVOR, "ls": "--"},  #Escenario con viento a favor
        "En contra": {"w": 5.0, "theta": np.pi, "color": COLOR_CONTRA, "ls": "-."},  #Escenario con viento en contra
    }

    registros = []                                                              #Lista de diccionarios para cada uno de los 72 escenarios

    for nombre_sujeto, p_sujeto in sujetos.items():                             #Recorre todos los corredores cargados
        for dist in distancias:                                                 #Recorre d = 100 m y d = 1000 m
            t_lim = 40.0 if dist == 100.0 else 400.0                            #Horizonte temporal suficiente segun distancia
            for nombre_esc, esc in escenarios.items():                          #Recorre los 3 escenarios principales de viento
                p_sim = dict(p_sujeto)                                          #Copia los parametros del corredor
                p_sim["w"] = esc["w"]                                           #Asigna magnitud del viento [m/s]
                p_sim["theta"] = esc["theta"]                                   #Asigna angulo del viento [rad]

                sim = _simular_rk4_completa(                                    #Simula trayectoria completa para la distancia y escenario actuales
                    p_sim, x_meta=dist, t_max=t_lim, dt=0.01
                )
                v_term, _, _, _ = _vterm_biseccion_py(                          #Calcula velocidad terminal teórica en este escenario
                    m=p_sim["m"], pcp=p_sim["Pcp"], mu=p_sim["mu"],
                    cd0=p_sim["Cd0"], area=p_sim["A"],
                    w=p_sim["w"], theta=p_sim["theta"]
                )

                v_max = float(np.max(sim["v"])) if sim["n"] > 0 else 0.0        #Velocidad maxima alcanzada en el recorrido [m/s]
                a_max = float(np.max(sim["a"])) if sim["n"] > 0 else 0.0        #Aceleración maxima alcanzada [m/s^2]

                registros.append({                                              #Añade fila con metricas del escenario actual
                    "Sujeto": nombre_sujeto,                                    #Nombre del corredor
                    "Categoria": p_sujeto["categoria"],                         #Categoria del corredor
                    "Distancia_m": float(dist),                                 #Distancia evaluada [m]
                    "Escenario": nombre_esc,                                    #Nombre del escenario de viento
                    "Condicion_atmosferica": f"{nombre_esc} (w={esc['w']:.1f} m/s, theta={esc['theta']:.4f} rad)",  # Descripción del viento
                    "w_ms": float(esc["w"]),                                    #Magnitud del viento [m/s]
                    "theta_rad": float(esc["theta"]),                           #Angulo del viento [rad]
                    "Tiempo_llegada_s": float(sim["t_meta"]),                   #Tiempo de llegada a la distancia [s]
                    "Velocidad_max_ms": v_max,                                  #Velocidad maxima alcanzada [m/s]
                    "Aceleracion_max_ms2": a_max,                               #Aceleración maxima alcanzada [m/s^2]
                    "Velocidad_terminal_ms": float(v_term),                     #Velocidad terminal teórica [m/s]
                    "Alcanzo_meta": bool(sim["meta"]),                          #Indica si cruzó la meta
                })

    df_72 = pd.DataFrame(registros)                                             #Tabla estructurada con todos los escenarios simulados
    ruta_csv = os.path.join("simulacion02_72_escenarios.csv")                   #Ruta de salida del CSV de resultados
    df_72.to_csv(ruta_csv, index=False)                                         #Exporta la tabla a CSV sin indice numerico

    resultados_cruzado_12 = {}                                                  #Almacena el barrido de viento cruzado para cada sujeto
    for nombre_sujeto, p_sujeto in sujetos.items():                             #Evalua theta en [0, pi] para cada corredor
        res_i = evaluar_viento_cruzado(
            p_sujeto, w_const=5.0, n_angulos=37, x_meta=100.0)
        
        resultados_cruzado_12[nombre_sujeto] = res_i                            #Guarda resultados angulares del sujeto actual
        cumple_i = bool(np.all(res_i["cumple_fric_lateral"]))                   #Verifica cumplimiento del limite lateral en todo [0, pi]
        print(                                                                  #Imprime diagnóstico de fuerza lateral maxima vs. fricción
            f"[OK] Viento cruzado ({nombre_sujeto:<24}:  "
            f"F_lat_max={np.max(res_i['f_lat_max']):.2f} N vs "
            f"mu*m*g={res_i['f_fric_max']:.2f} N | Cumple limite lateral: {cumple_i}")

    res_cruzado = resultados_cruzado_12.get("Usain Bolt", next(iter(resultados_cruzado_12.values())))  #Referencia de compatibilidad

    fig, axes = plt.subplots(2, 2, figsize=(15, 11))                            #Crea figura con cuadricula 2x2 de subgraficas
    ax_12, ax_comp = axes[0, 0], axes[0, 1]                                     #Grafica 1 (arriba izq) y Grafica 2 (arriba der)
    ax_theta, ax_vterm = axes[1, 0], axes[1, 1]                                 #Grafica 3 (abajo izq) y Grafica 4 (abajo der)

    nombres_12 = list(sujetos.keys())                                           #Lista ordenada de nombres de los sujetos
    idx_12 = np.arange(len(nombres_12))                                         #Indices numericos para el eje X

    #Tiempo de llegada en 100 m para los 12 sujetos (sin viento)
    df_100_nulo = df_72[(df_72["Distancia_m"] == 100.0) & (df_72["Escenario"] == "Sin viento")]  #Filtra 100 m sin viento
    t_12_nulo = [                                                               #Extrae tiempos t_100 sin viento en el orden de nombres_12
        float(df_100_nulo[df_100_nulo["Sujeto"] == s]["Tiempo_llegada_s"].iloc[0])             #Obtiene t_100 del sujeto s
        for s in nombres_12                                                     #Recorre cada sujeto en orden
    ]
    ax_12.bar(idx_12, t_12_nulo, color=COLOR_NULO, width=0.65)                  #Dibuja grafico de barras para 100 m sin viento
    ax_12.set_xticks(idx_12)                                                    #Posiciona marcas en el eje X
    ax_12.set_xticklabels(nombres_12, rotation=35, ha="right")                  #Etiqueta cada barra con el nombre del corredor
    ax_12.set_ylabel("Tiempo de llegada $t_{100}$ [s]")                         #Etiqueta del eje Y
    ax_12.set_title("9.a. Tiempo de Llegada (100 m, Sin Viento)")

    #Comparación del tiempo con viento favorable, nulo y contrario (100 m)
    df_100_todos = df_72[df_72["Distancia_m"] == 100.0]                         #Filtra simulaciones de 100 m en todos los escenarios
    ancho = 0.26                                                                #Ancho de cada barra agrupada

    t_fav = [                                                                   #Tiempos en 100 m con viento a favor
        float(df_100_todos[(df_100_todos["Sujeto"] == s) & (df_100_todos["Escenario"] == "A favor")]["Tiempo_llegada_s"].iloc[0])
        for s in nombres_12                                                     #Recorre cada sujeto
    ]
    t_nulo = [                                                                  #Tiempos en 100 m sin viento
        float(df_100_todos[(df_100_todos["Sujeto"] == s) & (df_100_todos["Escenario"] == "Sin viento")]["Tiempo_llegada_s"].iloc[0])
        for s in nombres_12                                                     #Recorre cada sujeto
    ]
    t_contra = [                                                                #Tiempos en 100 m con viento en contra
        float(df_100_todos[(df_100_todos["Sujeto"] == s) & (df_100_todos["Escenario"] == "En contra")]["Tiempo_llegada_s"].iloc[0])
        for s in nombres_12                                                     #Recorre cada sujeto
    ]

    ax_comp.bar(idx_12 - ancho, t_fav, ancho, label="A favor (w=5 m/s, $\\theta=0$)", color=COLOR_FAVOR)            #Barras de viento a favor
    ax_comp.bar(idx_12, t_nulo, ancho, label="Sin viento (w=0 m/s)", color=COLOR_NULO)                              #Barras sin viento
    ax_comp.bar(idx_12 + ancho, t_contra, ancho, label="En contra (w=5 m/s, $\\theta=\\pi$)", color=COLOR_CONTRA)   #Barras de viento en contra
    ax_comp.set_xticks(idx_12)                                                  #Posiciona marcas en el eje X
    ax_comp.set_xticklabels(nombres_12, rotation=35, ha="right")                #Etiqueta cada grupo de barras
    ax_comp.set_ylabel("Tiempo de llegada $t_{100}$ [s]")                       #Etiqueta del eje Y
    ax_comp.set_title("9.b. Comparación: A Favor, Sin Viento y En Contra (100 m)")
    ax_comp.legend(loc="upper right")                                           #Muestra leyenda de escenarios

    paleta_12 = plt.cm.tab20(np.linspace(0.0, 1.0, len(nombres_12)))            #Colores diferenciados para cada corredor
    estilos_linea = ["-", "--", "-.", ":"]                                      #Estilos de linea alternados para mayor claridad

    #Tiempo de llegada en función de theta
    for i, nombre_s in enumerate(nombres_12):                                     #Traza curva t_100(theta) para cada sujeto
        datos_s = resultados_cruzado_12[nombre_s]                                 #Datos angulares del sujeto i
        ax_theta.plot(                                                            #Dibuja t_meta frente a theta en grados
            datos_s["theta_deg"], datos_s["t_meta"],                              #Ejes X (angulo en grados) y Y (tiempo en 100 m)
            color=paleta_12[i], linestyle=estilos_linea[i % len(estilos_linea)],  #Color y estilo de linea del sujeto
            linewidth=2.0, label=nombre_s                                         #Grosor y etiqueta del sujeto en leyenda
        )

    ax_theta.axvline(90.0, color=COLOR_CRUZADO, linestyle="--", linewidth=1.3, label="Cruzado puro ($\\theta=90^\\circ$)")
    ax_theta.set_xlabel("Angulo del viento $\\theta$ [grados]")                 #Etiqueta del eje X
    ax_theta.set_ylabel("Tiempo de llegada $t_{100}(\\theta)$ [s]")             #Etiqueta del eje Y
    ax_theta.set_title("9.c. Tiempo de Llegada vs. Angulo del Viento $\\theta$")     #Titulo de la tercera subgrafica
    ax_theta.legend(loc="upper left", ncol=2, fontsize=8)

    #Velocidad terminal en función de la dirección del viento theta
    for i, nombre_s in enumerate(nombres_12):                                       #Traza curva v_term(theta) para cada sujeto
        datos_s = resultados_cruzado_12[nombre_s]                                   #Datos angulares del sujeto i
        ax_vterm.plot(                                                              #Dibuja v_term frente a theta en grados
            datos_s["theta_deg"], datos_s["v_term"],                                #Ejes X (angulo en grados) y Y (velocidad terminal)
            color=paleta_12[i], linestyle=estilos_linea[i % len(estilos_linea)],    #Color y estilo de linea del sujeto
            linewidth=2.0, label=nombre_s                                           #Grosor y etiqueta del sujeto en leyenda
        )
    
    ax_vterm.axvline(90.0, color=COLOR_CRUZADO, linestyle="--", linewidth=1.3, label="Cruzado puro ($\\theta=90^\\circ$)")
    ax_vterm.set_xlabel("Angulo del viento $\\theta$ [grados]")                        #Etiqueta del eje X
    ax_vterm.set_ylabel("Velocidad terminal $v_{\\mathrm{term}}(\\theta)$ [m/s]")      #Etiqueta del eje Y
    ax_vterm.set_title("9.c Velocidad Terminal vs. Dirección del Viento")
    ax_vterm.legend(loc="upper right", ncol=2, fontsize=8)                      #Leyenda en dos columnas
    plt.tight_layout()                                                          #Ajusta margenes y separación entre subgraficas
    os.makedirs("figuras", exist_ok=True)                                       #Crea el directorio "figuras" si aun no existe
    ruta_fig = os.path.join("figuras", "simulacion2_viento.png")                #Ruta de guardado de la figura final
    plt.savefig(ruta_fig, dpi=200, bbox_inches="tight")                         #Guarda la figura en alta resolución
    plt.show()                                                                  #Muestra la figura en pantalla

    return df_72, res_cruzado                                                   #Retorna tabla completa y referencia de viento cruzado

if __name__ == "__main__":                                                      #Ejecuta el script principal solo si se corre directamente
    ejecutar_simulacion_2()                                                     #Llama a la función principal de la simulación 2
