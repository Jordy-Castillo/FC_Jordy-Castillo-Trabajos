import os                                                                       #Manejo de rutas y creación de directorios de salida
import numpy as np
import pandas as pd                                                             #Lectura del CSV de sujetos y exportación de tablas
import matplotlib.pyplot as plt
import dinamica
from datos import cargar_sujetos_csv
from simulacion_base import simular_rk4_completa

f_mod = dinamica.modulo_dinamica                                                #Acceso directo a "modulo_dinamica" en Fortran
RHO_AIRE = float(f_mod.rho)                                                     #Densidad del aire coherente con el módulo Fortran [kg/m^3]
G_GRAVEDAD = float(f_mod.g)                                                     #Aceleración de la gravedad [m/s^2]

#Paleta de colores ya establecida
COLOR_SIN_FATIGA = "#162A54"                                                    #Azul oscuro: Caso A (sin fatiga, f_inf = 1)
COLOR_CON_FATIGA = "#B02A20"                                                    #Rojo: Caso B (con fatiga progresiva)
COLOR_RESERVA = "#2E7D32"                                                       #Verde: fracción de reserva energetica consumida Phi(t)
COLOR_CRITICA = "#C9972C"                                                       #Dorado: potencia critica Pcp / referencia
COLOR_FICTICIO = "#5E35B1"                                                      #Morado: personajes ficticios con fatiga humana

#Configuración global de Matplotlib
plt.rcParams.update({
    "font.size": 11,                                                            #Tamaño base de fuente
    "axes.labelsize": 12,                                                       #Tamaño de etiquetas de ejes
    "axes.titlesize": 13,                                                       #Tamaño de titulos de subgraficas
    "xtick.labelsize": 10,                                                      #Tamaño de marcas del eje X
    "ytick.labelsize": 10,                                                      #Tamaño de marcas del eje Y
    "legend.fontsize": 9.5,                                                     #Tamaño de texto en leyendas
    "figure.dpi": 200,                                                          #Resolución de salida en pantalla/archivo
    "axes.grid": True,                                                          #Habilita cuadricula de apoyo
    "grid.alpha": 0.3,                                                          #Transparencia de la cuadricula
})

#Reutilizamos el integrador comun de simulacion_base.py
_simular_rk4_completa = simular_rk4_completa

def _phi_fortran_vec(W_arr, W0_prime):
    """Evalua Phi(t) = 1 - W'(t)/W'_0 llamando a f_mod.fraccion_fatiga en cada paso."""
    w_vec = np.asarray(W_arr, dtype=np.float64)                                 #Arreglo de reserva W'(t) [J]
    w0_val = float(W0_prime)                                                    #Reserva inicial W'_0 [J]
    if w0_val <= 0.0 or len(w_vec) == 0:                                        #Verifica si hay reserva valida o pasos disponibles
        return np.zeros_like(w_vec, dtype=np.float64)                           #Devuelve ceros si no hay reserva inicial definida
    return np.array(                                                            #Invoca f_mod.fraccion_fatiga para cada elemento de W'(t)
        [float(f_mod.fraccion_fatiga(float(w_i), w0_val)) for w_i in w_vec],    #Evalua fracción de fatiga en cada instante
        dtype=np.float64                                                        #Tipo flotante de doble precisión
    )

def _fuerza_fatiga_fortran_vec(v_arr, P_arr, P0):
    """Evalua F_fat(x) llamando directamente a f_mod.fuerza_fatiga del módulo Fortran"""
    v_vec = np.asarray(v_arr, dtype=np.float64)                                 #Velocidad a lo largo de la trayectoria [m/s]
    p_vec = np.asarray(P_arr, dtype=np.float64)                                 #Potencia instantanea P(t) [W]
    p0_val = float(P0)                                                          #Potencia inicial P0 [W]
    return np.array(                                                            #Llama a f_mod.fuerza_fatiga(v, P, P0) en Fortran
        [                                                                       #Construye lista con fuerza perdida por fatiga en cada paso
            float(f_mod.fuerza_fatiga(float(v_i), float(p_i), p0_val))          #Evalua F_fat en el paso i
            for v_i, p_i in zip(v_vec, p_vec)                                   #Recorre velocidad y potencia simultaneamente
        ],                                                                      #Cierra comprensión de lista
        dtype=np.float64                                                        #Tipo flotante de doble precisión
    )                                                                           #Cierra construcción del arreglo F_fat(x)

def ejecutar_simulacion_3(ruta_sujetos_csv="/content/sujetos_parametros.csv"):
    """Ejecuta la Fase 10 siguiendo la nueva estructura (10.1 a 10.5) con f_mod"""
    sujetos = cargar_sujetos_csv(ruta_sujetos_csv)                              #Carga los 12 sujetos desde el CSV de la Fase 1

#------------------------------------------------------------------------------#
#----------  PARTE (10.1): DEFINIR DISTANCIAS Y SIMULAR CASOS A Y B ------------
#------------------------------------------------------------------------------#
    distancias = [100.0, 200.0, 400.0, 1000.0]                                  #Distancias evaluadas d in {100, 200, 400, 1000} m
    registros_comparativos = []                                                 #Almacena resultados de Caso A vs Caso B
    trayectorias_detalle = {}                                                   #Guarda trayectorias en 400 m para graficas 10.3 y 10.4

    print(f"\n{'Sujeto':<24} | {'Dist [m]':<8} | {'t_CasoA [s]':<12} | {'t_CasoB [s]':<12} | {'Delta_t [s]':<11} | {'Penaliz. (%)':<12}")
    print("------------------------------------------------------------------------------------------")

    for nombre, p_base in sujetos.items():                                      #Recorre los 12 corredores cargados desde el CSV
        es_real = (str(p_base["categoria"]).strip().lower() == "real")          #Identifica si el sujeto pertenece a la categoria Real

        for dist in distancias:                                                 #Recorre las 4 distancias
            t_lim = 60.0 if dist <= 400.0 else 400.0                            #Tiempo limite suficiente para completar la distancia

            #Caso A: Sin fatiga (f_inf = 1 -> P(t) = P0)
            p_casoA = dict(p_base)                                              #Copia parametros base del sujeto
            p_casoA["Pcp"] = float(p_base["P0"])                                #Iguala Pcp a P0 para que f_inf = Pcp / P0 = 1.0
            p_casoA["W0_prime"] = 0.0                                           #Sin reserva de fatiga activa
            p_casoA["tauP"] = 0.0                                               #Sin decaimiento temporal
            p_casoA["usar_fatiga"] = False                                      #Desactiva fatiga en el módulo Fortran
            p_casoA["w"] = 0.0                                                  #Sin viento para aislar el efecto de la fatiga
            p_casoA["theta"] = 0.0                                              #Angulo nulo [rad]

            sim_A = _simular_rk4_completa(p_casoA, x_meta=dist, t_max=t_lim, dt=0.01)  #Simula Caso A con RK4 en Fortran

            #Caso B: Con fatiga (f_inf = Pcp / P0 < 1 -> potencia decae progresivamente)
            p_casoB = dict(p_base)                                              #Copia parametros base del sujeto
            p_casoB["w"] = 0.0                                                  #Sin viento [m/s]
            p_casoB["theta"] = 0.0                                              #Angulo nulo [rad]

            if es_real:                                                         #Aplica fisiologia con fatiga en los corredores reales
                p_casoB["usar_fatiga"] = True                                   #Activa decaimiento exponencial en Fortran
                f_inf_B = float(p_casoB["Pcp"]) / float(p_casoB["P0"])          #Factor asintótico f_inf = Pcp / P0 < 1
            else:                                                               #Si el sujeto no es real (ficticio)
                p_casoB["Pcp"] = float(p_base["P0"])                            #Mantiene estado canónico sin fatiga en el Caso B general
                p_casoB["tauP"] = 0.0                                           #Sin constante temporal de fatiga
                p_casoB["usar_fatiga"] = False                                  #Fatiga desactivada en Fortran
                f_inf_B = 1.0                                                   #f_inf = 1.0 en estado canónico ficticio

            sim_B = _simular_rk4_completa(p_casoB, x_meta=dist, t_max=t_lim, dt=0.01)  #Simula Caso B con RK4 en Fortran

#------------------------------------------------------------------------------#
#-----------------  PARTE (10.2): CALCULAR TIEMPO DE LLEGADA  ------------------
#------------------------------------------------------------------------------#
            t_A = float(sim_A["t_meta"])                                        #Tiempo de llegada t(d) en Caso A [s]
            t_B = float(sim_B["t_meta"])                                        #Tiempo de llegada t(d) en Caso B [s]
            delta_t = t_B - t_A                                                 #Diferencia de tiempo por fatiga [s]
            inc_pct = (delta_t / t_A) * 100.0 if t_A > 0.0 else 0.0             #Incremento porcentual del tiempo [%]

            v_max_A = float(np.max(sim_A["v"])) if sim_A["n"] > 0 else 0.0      #Velocidad maxima en Caso A [m/s]
            v_max_B = float(np.max(sim_B["v"])) if sim_B["n"] > 0 else 0.0      #Velocidad maxima en Caso B [m/s]

            registros_comparativos.append({                                     #Guarda fila de comparación para el CSV
                "Sujeto": nombre,                                               #Nombre del corredor
                "Categoria": p_base["categoria"],                               #Categoria ("Real" o "Ficticio")
                "Distancia_m": float(dist),                                     #Distancia de carrera [m]
                "f_inf_CasoB": f_inf_B,                                         #Factor Pcp/P0 del Caso B
                "Tiempo_SinFatiga_s": t_A,                                      #Tiempo de llegada sin fatiga [s]
                "Tiempo_ConFatiga_s": t_B,                                      #Tiempo de llegada con fatiga [s]
                "Delta_Tiempo_s": delta_t,                                      #Diferencia t_B - t_A [s]
                "Incremento_Porcentual": inc_pct,                               #Penalización porcentual [%]
                "V_max_SinFatiga_ms": v_max_A,                                  #Velocidad maxima sin fatiga [m/s]
                "V_max_ConFatiga_ms": v_max_B,                                  #Velocidad maxima con fatiga [m/s]
                "V_meta_SinFatiga_ms": float(sim_A["v_meta"]),                  #Velocidad en meta sin fatiga [m/s]
                "V_meta_ConFatiga_ms": float(sim_B["v_meta"]),                  #Velocidad en meta con fatiga [m/s]
            })

            if dist == 400.0 and es_real:                                       #Guarda trayectorias de 400 m para analisis detallado
                trayectorias_detalle[nombre] = {                                #Almacena parametros y simulaciones de 400 m
                    "param_B": p_casoB,                                         #Parametros del Caso B
                    "sim_A": sim_A,                                             #Trayectoria del Caso A
                    "sim_B": sim_B,                                             #Trayectoria del Caso B
                }

            if es_real:                                                         #Imprime tabla comparativa en consola para corredores reales
                print(
                    f"{nombre:<24} | {dist:<8.0f} | {t_A:<12.4f} | "
                    f"{t_B:<12.4f} | +{delta_t:<10.4f} | +{inc_pct:<10.2f}%"
                )

    df_fatiga = pd.DataFrame(registros_comparativos)                            #Construye DataFrame con todos los escenarios
    ruta_csv_fatiga = os.path.join("simulacion03_fatiga_comparacion.csv")       #Ruta de salida del CSV comparativo
    df_fatiga.to_csv(ruta_csv_fatiga, index=False)                              #Guarda resultados a CSV

#------------------------------------------------------------------------------#
#----------  PARTE (10.5): APLICAR FATIGA HUMANA A PERSONAJES FICTICIOS  -------
#------------------------------------------------------------------------------#
    F_INF_HUMANA = 0.53                                                         #Factor de potencia critica humana promedio (f_inf = 0.53)
    TAU_P_HUMANA = 12.5                                                         #Constante de tiempo de fatiga humana [s]
    W0_HUMANA = 15000.0                                                         #Reserva anaeróbica humana promedio W'_0 [J]

    registros_ficticios_humana = []                                             #Almacena resultados de ficticios bajo fatiga humana

    print("----------------------------------------------------------------------")
    print("   PASO 10.5: PERSONAJES FICTICIOS CON FISIOLOGIA HUMANA")
    print("----------------------------------------------------------------------")
    print(f"{'Personaje':<20} | {'Dist [m]':<8} | {'t_Canon [s]':<12} | {'t_FatHum [s]':<13} | {'v_max_Can':<10} | {'v_max_Hum':<10}")
    print("----------------------------------------------------------------------")

    for nombre, p_base in sujetos.items():                                      #Recorre unicamente los personajes ficticios
        if str(p_base["categoria"]).strip().lower() == "real":                  #Verifica si el sujeto es real
            continue                                                            #Salta los corredores reales

        for dist in distancias:                                                 #Evalua en {100, 200, 400, 1000} m
            t_lim_f = 120.0 if dist <= 400.0 else 600.0                         #Horizonte temporal ampliado para escenarios fatigados

            #Escenario canónico original (sin fatiga, Pcp = P0)
            p_canon = dict(p_base)                                              #Copia parametros base del personaje
            p_canon["Pcp"] = float(p_base["P0"])                                #Sin caida de potencia critica (Pcp = P0)
            p_canon["tauP"] = 0.0                                               #Sin constante temporal de fatiga
            p_canon["usar_fatiga"] = False                                      #Fatiga desactivada
            p_canon["w"] = 0.0                                                  #Sin viento [m/s]
            p_canon["theta"] = 0.0                                              #Angulo de viento nulo [rad]
            sim_canon = _simular_rk4_completa(p_canon, x_meta=dist, t_max=t_lim_f, dt=0.01)  #Simula escenario canónico con RK4

            #Escenario hipotetico con fatiga humana promedio
            p_hum = dict(p_base)                                                #Copia parametros base del personaje
            p_hum["Pcp"] = float(p_base["P0"]) * F_INF_HUMANA                   #Potencia critica reducida al 53% de P0 [W]
            p_hum["W0_prime"] = float(W0_HUMANA)                                #Reserva anaeróbica humana W'_0 = 15000 J
            p_hum["tauP"] = float(TAU_P_HUMANA)                                 #Constante de decaimiento tauP = 12.5 s
            p_hum["usar_fatiga"] = True                                         #Activa fatiga en el módulo Fortran
            p_hum["w"] = 0.0                                                    #Sin viento [m/s]
            p_hum["theta"] = 0.0                                                #Angulo de viento nulo [rad]
            sim_hum = _simular_rk4_completa(p_hum, x_meta=dist, t_max=t_lim_f, dt=0.01)  #Simula con fatiga humana usando RK4

            t_can = float(sim_canon["t_meta"])                                  #Tiempo de llegada canónico [s]
            t_hum = float(sim_hum["t_meta"])                                    #Tiempo de llegada con fatiga humana [s]
            vmax_can = float(np.max(sim_canon["v"])) if sim_canon["n"] > 0 else 0.0  #Velocidad maxima canónica [m/s]
            vmax_hum = float(np.max(sim_hum["v"])) if sim_hum["n"] > 0 else 0.0      #Velocidad maxima con fatiga humana [m/s]

            registros_ficticios_humana.append({                                 #Registra metricas de comparación canónico vs humano
                "Personaje": nombre,                                            #Nombre del personaje ficticio
                "Distancia_m": float(dist),                                     #Distancia evaluada [m]
                "Tiempo_Canonico_s": t_can,                                     #Tiempo de llegada canónico [s]
                "Tiempo_FatigaHumana_s": t_hum,                                 #Tiempo de llegada con fatiga humana [s]
                "Delta_Tiempo_s": t_hum - t_can,                                #Diferencia de tiempo [s]
                "Incremento_Porcentual": ((t_hum - t_can) / t_can) * 100.0 if t_can > 0.0 else 0.0,  #Incremento porcentual [%]
                "V_max_Canonico_ms": vmax_can,                                  #Velocidad maxima canónica [m/s]
                "V_max_FatigaHumana_ms": vmax_hum,                              #Velocidad maxima con fatiga humana [m/s]
            })

            if dist == 100.0:                                                   #Muestra resumen de 100 m en consola
                print(
                    f"{nombre:<20} | {dist:<8.0f} | {t_can:<12.4f} | "
                    f"{t_hum:<13.4f} | {vmax_can:<10.2f} | {vmax_hum:<10.2f}"
                )

    df_ficticios_hum = pd.DataFrame(registros_ficticios_humana)                 #Tabla del experimento especial con personajes ficticios
    ruta_csv_fict = os.path.join("simulacion03_ficticios_fatiga_humana.csv")    #Ruta de salida CSV para Paso 10.5
    df_ficticios_hum.to_csv(ruta_csv_fict, index=False)                         #Guarda resultados a CSV

#------------------------------------------------------------------------------#
#-----  PARTES (10.3) Y (10.4): POTENCIA, RESERVA Phi(t) Y FUERZA F_fat(x) -----
#------------------------------------------------------------------------------#

    fig1, axes1 = plt.subplots(2, 2, figsize=(15, 11))                          #Lienzo 2x2 para graficas 10.2, 10.3 y 10.4
    ax_pot, ax_phi = axes1[0, 0], axes1[0, 1]                                   #Arriba izq: P(t) | Arriba der: Phi(t)
    ax_ffat, ax_bar_real = axes1[1, 0], axes1[1, 1]                             #Abajo izq: F_fat(x) | Abajo der: Comparación t(d)

    nombres_reales = [n for n in sujetos.keys() if str(sujetos[n]["categoria"]).strip().lower() == "real"]  #Lista de sujetos reales
    colores_reales = ["#162A54", "#B02A20", "#2E7D32", "#C9972C"]               #Colores asignados a cada sujeto real

    #10.3a: Potencia vs tiempo P(t) (400 m, Caso B)
    for i, nombre_r in enumerate(nombres_reales):                               #Grafica P(t) para cada sujeto real
        datos_400 = trayectorias_detalle[nombre_r]                              #Recupera trayectorias de 400 m del sujeto
        sim_B = datos_400["sim_B"]                                              #Simulación Caso B en 400 m
        p_B = datos_400["param_B"]                                              #Parametros del Caso B
        ax_pot.plot(                                                            #Dibuja curva de potencia instantanea P(t)
            sim_B["t"], sim_B["P"] / 1000.0,                                    #Potencia instantanea en [kW]
            color=colores_reales[i % len(colores_reales)], linewidth=2.0,       #Color y grosor de linea
            label=f"{nombre_r} ($P_0$={p_B['P0']/1000:.2f} kW)"                 #Etiqueta con potencia inicial en kW
        )
        ax_pot.axhline(                                                         #Linea horizontal en la potencia critica Pcp [kW]
            p_B["Pcp"] / 1000.0, color=colores_reales[i % len(colores_reales)], #Nivel de potencia critica en kW y color del sujeto
            linestyle=":", linewidth=1.1, alpha=0.8                             #Estilo punteado y transparencia
        )
    ax_pot.set_xlabel("Tiempo $t$ [s]")                                         #Etiqueta eje X
    ax_pot.set_ylabel("Potencia $P(t)$ [kW]")                                   #Etiqueta eje Y
    ax_pot.set_title("10.a. Potencia vs. Tiempo $P(t)$ (400 m)")                 #Titulo de subgrafica de potencia
    ax_pot.legend(loc="upper right", fontsize=8.5)                              #Muestra leyenda en esquina superior derecha

    #10.3b: Fracción de reserva de energia consumida
    for i, nombre_r in enumerate(nombres_reales):                               #Grafica Phi(t) usando la función de Fortran
        datos_400 = trayectorias_detalle[nombre_r]                              #Recupera trayectorias de 400 m del sujeto
        sim_B = datos_400["sim_B"]                                              #Simulación Caso B en 400 m
        p_B = datos_400["param_B"]                                              #Parametros del Caso B
        w0_efectivo = float(p_B["tauP"]) * (float(p_B["P0"]) - float(p_B["Pcp"])) if float(p_B["tauP"]) > 0.0 else float(p_B["W0_prime"])
        phi_t = _phi_fortran_vec(sim_B["W"], w0_efectivo)                       #Llama a f_mod.fraccion_fatiga en Fortran

        ax_phi.plot(                                                            #Dibuja fracción consumida Phi(t) en porcentaje
            sim_B["t"], phi_t * 100.0,                                          #Porcentaje consumido de la reserva [%]
            color=colores_reales[i % len(colores_reales)], linewidth=2.0,       #Color y grosor de linea
            label=nombre_r                                                      #Etiqueta del sujeto real
        )
    ax_phi.axhline(100.0, color="black", linestyle="--", linewidth=1.1, label="Reserva agotada ($\\Phi = 1$)")  #Linea de referencia del 100% consumido
    ax_phi.set_xlabel("Tiempo $t$ [s]")                                         #Etiqueta eje X
    ax_phi.set_ylabel("Fracción consumida $\\Phi(t)$ [%]")                      #Etiqueta eje Y
    ax_phi.set_title("10.b. Fracción de Reserva Consumida $\\Phi(t)$ (400 m)")
    ax_phi.set_ylim(-2.0, 108.0)                                                #Margen vertical limpio de 0% a 100%
    ax_phi.legend(loc="lower right", fontsize=8.5)                              #Muestra leyenda en esquina inferior derecha

    #10.4: Fuerza perdida por fatiga F_fat(x)
    for i, nombre_r in enumerate(nombres_reales):                               #Grafica F_fat(x) en función de x [m]
        datos_400 = trayectorias_detalle[nombre_r]                              #Recupera trayectorias de 400 m del sujeto
        sim_B = datos_400["sim_B"]                                              #Simulación Caso B en 400 m
        p_B = datos_400["param_B"]                                              #Parametros del Caso B
        f_fat_x = _fuerza_fatiga_fortran_vec(sim_B["v"], sim_B["P"], p_B["P0"]) #Llama a f_mod.fuerza_fatiga en Fortran

        ax_ffat.plot(                                                           #Dibuja F_fat(x) contra posición x
            sim_B["x"], f_fat_x,                                                #Fuerza perdida por fatiga [N] vs posición x [m]
            color=colores_reales[i % len(colores_reales)], linewidth=2.0,       #Color y grosor de linea
            label=nombre_r                                                      #Etiqueta del sujeto real
        )
    ax_ffat.set_xlabel("Posición $x$ [m]")                                      #Etiqueta eje X
    ax_ffat.set_ylabel("Fuerza perdida por fatiga $F_{\\mathrm{fat}}(x)$ [N]")  #Etiqueta eje Y
    ax_ffat.set_title("10.c Fuerza Perdida por Fatiga $F_{\\mathrm{fat}}(x)$ (400 m)")  #Titulo de subgrafica F_fat(x)
    ax_ffat.legend(loc="upper left", fontsize=8.5)                              #Muestra leyenda en esquina superior izquierda

    #10.2: Incremento porcentual del tiempo de llegada por fatiga en {100, 200, 400, 1000} m
    df_reales = df_fatiga[df_fatiga["Sujeto"].isin(nombres_reales)]             #Filtra filas correspondientes a sujetos reales
    idx_r = np.arange(len(nombres_reales))                                      #Indices del eje X para sujetos reales
    ancho_r = 0.19                                                              #Ancho de cada barra por distancia
    colores_dist = ["#64B5F6", "#1E88E5", "#1565C0", "#0D47A1"]                 #Escala de azules para las 4 distancias

    for j, d_val in enumerate(distancias):                                      #Agrupa barras por distancia evaluada
        vals_pct = [                                                            #Extrae incremento porcentual de cada sujeto en d_val
            float(df_reales[(df_reales["Sujeto"] == s) & (df_reales["Distancia_m"] == d_val)]["Incremento_Porcentual"].iloc[0])  #Valor porcentual del sujeto s
            for s in nombres_reales                                             #Recorre cada sujeto real
        ]
        ax_bar_real.bar(                                                        #Dibuja serie de barras para la distancia d_val
            idx_r + (j - 1.5) * ancho_r, vals_pct, ancho_r,                     #Posición desplazada, altura y ancho de barra
            label=f"d = {int(d_val)} m", color=colores_dist[j]                  #Etiqueta de distancia y color asignado
        )
    ax_bar_real.set_xticks(idx_r)                                               #Posiciona marcas en el eje X
    ax_bar_real.set_xticklabels(nombres_reales, rotation=20, ha="right")        #Etiqueta cada sujeto en el eje X
    ax_bar_real.set_ylabel("Incremento de tiempo [%]")                          #Etiqueta eje Y
    ax_bar_real.set_title("10.c Comparación del Tiempo por Fatiga segun Distancia")
    ax_bar_real.legend(loc="upper left", fontsize=8.5)                          #Muestra leyenda de distancias

    plt.tight_layout()                                                          #Ajusta separación entre subgraficas
    ruta_fig1 = os.path.join("figuras", "simulacion3_fatiga.png") #Ruta de guardado de la Figura 1
    plt.savefig(ruta_fig1, dpi=200, bbox_inches="tight")
    plt.show()

    #Figura(10.5): Personajes ficticios canónicos vs fatiga humana
    fig2, (ax_fict_t, ax_fict_v) = plt.subplots(1, 2, figsize=(15, 5.8))

    nombres_fict = [n for n in sujetos.keys() if str(sujetos[n]["categoria"]).strip().lower() != "real"]  #Lista de personajes ficticios
    idx_f = np.arange(len(nombres_fict))                                        #Indices numericos para el eje X
    ancho_f = 0.35                                                              #Ancho de cada barra comparativa

    df_fict_100 = df_ficticios_hum[df_ficticios_hum["Distancia_m"] == 100.0]    #Filtra resultados de ficticios en 100 m
    t_can_100 = [float(df_fict_100[df_fict_100["Personaje"] == p]["Tiempo_Canonico_s"].iloc[0]) for p in nombres_fict]      #Tiempos canónicos
    t_hum_100 = [float(df_fict_100[df_fict_100["Personaje"] == p]["Tiempo_FatigaHumana_s"].iloc[0]) for p in nombres_fict]  #Tiempos con fatiga humana

    vmax_can_100 = [float(df_fict_100[df_fict_100["Personaje"] == p]["V_max_Canonico_ms"].iloc[0]) for p in nombres_fict]     #Velocidades maximas canónicas [m/s]
    vmax_hum_100 = [float(df_fict_100[df_fict_100["Personaje"] == p]["V_max_FatigaHumana_ms"].iloc[0]) for p in nombres_fict] #Velocidades maximas con fatiga humana [m/s]

    ax_fict_t.bar(idx_f - ancho_f / 2, t_can_100, ancho_f, label="Canónico (sin fatiga)", color=COLOR_SIN_FATIGA)               #Barras de tiempo canónico
    ax_fict_t.bar(idx_f + ancho_f / 2, t_hum_100, ancho_f, label="Con fatiga humana ($f_\\infty=0.53$)", color=COLOR_FICTICIO)  #Barras de tiempo con fatiga humana
    ax_fict_t.set_yscale("log")                                                 #Escala logaritmica para comparar órdenes de magnitud
    ax_fict_t.set_xticks(idx_f)                                                 #Posiciona marcas en el eje X
    ax_fict_t.set_xticklabels(nombres_fict, rotation=30, ha="right")            #Etiqueta cada personaje ficticio
    ax_fict_t.set_ylabel("Tiempo de llegada $t_{100}$ [s] (escala log)")        #Etiqueta eje Y
    ax_fict_t.set_title("10.5. Tiempos en 100 m: Canónico vs. Fatiga Humana")
    ax_fict_t.legend(loc="upper left", fontsize=8.5)                            #Muestra leyenda en esquina superior izquierda

    ax_fict_v.bar(idx_f - ancho_f / 2, vmax_can_100, ancho_f, label="Canónico (sin fatiga)", color=COLOR_SIN_FATIGA)           #Barras de velocidad maxima canónica
    ax_fict_v.bar(idx_f + ancho_f / 2, vmax_hum_100, ancho_f, label="Con fatiga humana ($W'_0=15$ kJ)", color=COLOR_FICTICIO)  #Barras de velocidad maxima con fatiga humana
    ax_fict_v.set_xticks(idx_f)                                                 #Posiciona marcas en el eje X
    ax_fict_v.set_xticklabels(nombres_fict, rotation=30, ha="right")            #Etiqueta cada personaje ficticio
    ax_fict_v.set_ylabel("Velocidad maxima $v_{\\max}$ [m/s]")                  #Etiqueta eje Y
    ax_fict_v.set_title("10.5. Velocidad Maxima en 100 m: Canónico vs. Fatiga Humana")
    ax_fict_v.legend(loc="upper right", fontsize=8.5)                           #Muestra leyenda en esquina superior derecha

    plt.tight_layout()                                                          #Ajusta espaciado de Figura 2
    ruta_fig2 = os.path.join("figuras", "simulacion3_ficticios_fatiga_humana.png")  #Ruta de guardado de la Figura 2
    plt.savefig(ruta_fig2, dpi=200, bbox_inches="tight")
    plt.show()

    return df_fatiga, df_ficticios_hum                                          #Retorna tablas comparativas generadas

if __name__ == "__main__":                                                      #Ejecuta la Fase 10 al correr el archivo directamente
    ejecutar_simulacion_3()                                                     #Llama a la función principal de la Fase 10
