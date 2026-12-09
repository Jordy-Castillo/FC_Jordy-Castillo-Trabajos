import numpy as np
import dinamica

f_mod = dinamica.modulo_dinamica                                                #Acceso al módulo Fortran


#--------------------------------------------------------------------------#
#------------------------ SIMULACION MEDIANTE RK4--------------------------#
#--------------------------------------------------------------------------#

def simular_rk4_completa(parametros, x_meta=100.0, t_max=60.0, dt=0.01, max_pasos=300000):
    """Integra la trayectoria mediante RK4 de Fortran. Recibe un diccionario con los parametros de un sujeto.
    Retorna las trayectorias y los datos de llegada a la meta"""

    #Extraer parametros del sujeto
    m = float(parametros["m"])                                                  #Masa del corredor [kg]
    cd0 = float(parametros["Cd0"])                                              #Coeficiente de arrastre aerodinamico base [-]
    area = float(parametros["A"])                                               #Area frontal proyectada [m^2]

    p0 = float(parametros["P0"])                                                #Potencia pico inicial [W]
    pcp = float(parametros["Pcp"])                                              #Potencia critica sostenida [W]
    tau_p = float(parametros["tauP"])                                           #Constante de tiempo de fatiga [s]

    mu = float(parametros["mu"])                                                #Coeficiente de fricción estatica [-]

    w = float(parametros.get("w", 0.0))                                         #Magnitud del viento [m/s] (0.0 por defecto)
    theta = float(parametros.get("theta", 0.0))                                 #Angulo del viento respecto a la pista [rad]

    usar_fatiga = bool(parametros.get("usar_fatiga", tau_p > 0.0))              #Activa o desactiva el modelo de fatiga en Fortran

    #Ejecutar la integración RK4 en Fortran
    salida = f_mod.integrar_trayectoria(
        m, cd0, area, p0, pcp, tau_p, mu,                                       #Parametros fisicos y fisiológicos del sujeto
        w, theta, usar_fatiga,                                                  #Condiciones atmosfericas y bandera de fatiga
        float(x_meta), float(t_max), float(dt),                                 #Distancia objetivo, tiempo limite y paso temporal
        2, int(max_pasos)                                                       #metodo=2 (RK4) y capacidad maxima del arreglo
    )

    #Desempaquetar los arreglos y banderas devueltos por Fortran
    (n_pasos, t_arr, x_arr, v_arr, a_arr, P_arr, W_arr, alcanzo_meta, estado_ok) = salida

    n = int(n_pasos)                                                            #Numero total de pasos validos ejecutados

    if n < 1:                                                                   #Verifica que se haya registrado al menos un paso
        raise RuntimeError("Fortran no devolvió pasos de integración")

    if not bool(estado_ok):                                                     #Verifica que no ocurrieran errores numericos (NaN/Inf)
        raise RuntimeError("La integración Fortran no terminó correctamente")

    #Recortar los arreglos al numero real de pasos
    t_rec = np.array(t_arr[:n], dtype=np.float64)                               #Vector de tiempos efectivos [s]
    x_rec = np.array(x_arr[:n], dtype=np.float64)                               #Vector de posiciones efectivas [m]
    v_rec = np.array(v_arr[:n], dtype=np.float64)                               #Vector de velocidades efectivas [m/s]
    a_rec = np.array(a_arr[:n], dtype=np.float64)                               #Vector de aceleraciones efectivas [m/s^2]
    P_rec = np.array(P_arr[:n], dtype=np.float64)                               #Vector de potencia instantanea [W]
    W_rec = np.array(W_arr[:n], dtype=np.float64)                               #Vector de reserva energetica anaeróbica W' [J]

    meta = bool(alcanzo_meta)                                                   #Indica si el sujeto cruzó la distancia x_meta

    #Calcular el instante de llegada mediante interpolación
    t_meta = float(t_rec[-1])                                                   #Tiempo final de respaldo si no cruza x_meta [s]
    v_meta = float(v_rec[-1])                                                   #Velocidad final de respaldo si no cruza x_meta [m/s]

    if meta and n >= 2:                                                         #Interpola solo si cruzó la meta y hay >=2 puntos

        k_cruce = n - 1                                                         #Indice por defecto donde ocurre el cruce

        for i in range(1, n):                                                   #Recorre la trayectoria buscando el cruce de meta

            if x_rec[i] >= float(x_meta):                                       #Detecta el primer paso que iguala o supera x_meta
                k_cruce = i                                                     #Guarda el indice posterior al cruce
                break                                                           #Detiene la busqueda al hallar el primer cruce

        #Llama a la subrutina Fortran de interpolación lineal entre k_cruce-1 y k_cruce
        t_meta, v_meta, _ = f_mod.instante_distancia(
            float(t_rec[k_cruce - 1]),                                          #Tiempo previo al cruce [s]
            float(x_rec[k_cruce - 1]),                                          #Posición previa al cruce [m]
            float(v_rec[k_cruce - 1]),                                          #Velocidad previa al cruce [m/s]
            float(W_rec[k_cruce - 1]),                                          #Reserva W' previa al cruce [J]

            float(t_rec[k_cruce]),                                              #Tiempo posterior al cruce [s]
            float(x_rec[k_cruce]),                                              #Posición posterior al cruce [m]
            float(v_rec[k_cruce]),                                              #Velocidad posterior al cruce [m/s]
            float(W_rec[k_cruce]),                                              #Reserva W' posterior al cruce [J]

            float(x_meta)                                                       #Distancia exacta de la meta [m]
        )

        t_meta = float(t_meta)                                                  #Convierte tiempo interpolado de llegada a float [s]
        v_meta = float(v_meta)                                                  #Convierte velocidad interpolada en meta a float [m/s]

    #Devolver los resultados
    return {
        "t": t_rec,                                                             #Arreglo de tiempos [s]
        "x": x_rec,                                                             #Arreglo de posiciones [m]
        "v": v_rec,                                                             #Arreglo de velocidades [m/s]
        "a": a_rec,                                                             #Arreglo de aceleraciones [m/s^2]
        "P": P_rec,                                                             #Arreglo de potencia [W]
        "W": W_rec,                                                             #Arreglo de reserva energetica [J]
        "n": n,                                                                 #Cantidad de pasos registrados
        "ok": bool(estado_ok),                                                  #Estado de validez numerica
        "meta": meta,                                                           #Confirmación de llegada a x_meta
        "t_meta": t_meta,                                                       #Tiempo exacto en x_meta [s]
        "v_meta": v_meta                                                        #Velocidad exacta en x_meta [m/s]
    }

#--------------------------------------------------------------------------#
#------------- VELOCIDAD TERMINAL MEDIANTE BISECCIÓN EN FORTRAN------------#
#--------------------------------------------------------------------------#

def calcular_velocidad_terminal(m, pcp, mu, cd0, area, w=0.0, theta=0.0, v_min=0.0, v_max=250.0):
    """Calcula la velocidad terminal usando la rutina de bisección de Fortran"""

    #Primera busqueda con el intervalo inicial
    v_term, iteraciones, error, convergio = (
        f_mod.calcular_vterm_biseccion(
            float(m),                                                           #Masa del sujeto [kg]
            float(pcp),                                                         #Potencia critica sostenida [W]
            float(mu),                                                          #Coeficiente de fricción estatica [-]
            float(cd0),                                                         #Coeficiente de arrastre base [-]
            float(area),                                                        #Area frontal [m^2]
            float(w),                                                           #Magnitud del viento [m/s]
            float(theta),                                                       #Angulo del viento [rad]
            float(v_min),                                                       #Limite inferior de busqueda [m/s]
            float(v_max),                                                       #Limite superior inicial de busqueda [m/s]
            1.0e-8,                                                             #Tolerancia absoluta de convergencia [m/s]
            250                                                                 #Numero maximo de iteraciones permitidas
        ))

    #Si no converge, ampliamos el intervalo superior
    if not bool(convergio):                                                     #Ocurre si el sujeto supera los 250 m/s (ej. ficticios)

        v_term, iteraciones, error, convergio = (
            f_mod.calcular_vterm_biseccion(
                float(m),                                                       #Masa del sujeto [kg]
                float(pcp),                                                     #Potencia critica sostenida [W]
                float(mu),                                                      #Coeficiente de fricción estatica [-]
                float(cd0),                                                     #Coeficiente de arrastre base [-]
                float(area),                                                    #Area frontal [m^2]
                float(w),                                                       #Magnitud del viento [m/s]
                float(theta),                                                   #Angulo del viento [rad]
                float(v_min),                                                   #Limite inferior de busqueda [m/s]
                5000.0,
                1.0e-8,
                300
            ))

    return (
        float(v_term),                                                          #Velocidad terminal calculada [m/s]
        int(iteraciones),                                                       #Iteraciones empleadas por bisección
        float(error),                                                           #Error estimado de la raiz [m/s]
        bool(convergio)                                                         #Indica si el metodo convergió con exito 
    )
