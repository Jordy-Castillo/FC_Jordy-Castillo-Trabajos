import os                                                                       #Manejo de rutas de archivos y comprobación de existencia
import numpy as np
import pandas as pd                                                             #Lectura, limpieza y validación tabular del CSV

def cargar_sujetos_csv(ruta_csv="/content/sujetos_parametros.csv", devolver_df=False):
    """Lee y valida los 12 sujetos desde sujetos_parametros.csv. Retorna un diccionario indexado por nombre"""

#--------------------------------------------------------------------------#
#----------------------- Buscar el archivo CSV ----------------------------#
#--------------------------------------------------------------------------#

    if not os.path.exists(ruta_csv):                                            #Verifica si el CSV existe en la ruta especificada
        ruta_local = os.path.basename(ruta_csv)                                 #Obtiene solo el nombre del archivo para buscar en local

        if os.path.exists(ruta_local):                                          #Comprueba si el archivo esta en el directorio actual
            ruta_csv = ruta_local                                               #Usa la ruta local encontrada
        else:                                                                   #Si no se encuentra en ninguna de las dos rutas
            raise FileNotFoundError(f"No se encontró el archivo CSV: {ruta_csv}")  #Lanza error indicando archivo faltante

#--------------------------------------------------------------------------#
#----------------- LEER ARCHIVO Y LIMPIAR ENCABEZADOS ---------------------#
#--------------------------------------------------------------------------#

    df = pd.read_csv(ruta_csv, sep=None, engine="python")                       #Lee el CSV detectando automaticamente el separador
    df.columns = [str(col).strip() for col in df.columns]                       #Elimina espacios al inicio y final de cada encabezado
    df = df.dropna(how="all")                                                   #Eliminar filas completamente vacias

#--------------------------------------------------------------------------#
#--------------- COMPROBAR QUE EXISTEN COLUMNAS NECESARIAS ----------------#
#--------------------------------------------------------------------------#

    columnas_necesarias = [                                                     #Lista obligatoria de columnas requeridas en el CSV
        "nombre",                                                               #Identificador del sujeto
        "clase",                                                                #Clase morfológica o biomecanica
        "m (kg)",                                                               #Masa corporal [kg]
        "h (m)",                                                                #Altura o longitud caracteristica [m]
        "Cd0",                                                                  #Coeficiente de arrastre aerodinamico [-]
        "A (m2)",                                                               #Area frontal proyectada [m^2]
        "P0 (W)",                                                               #Potencia inicial [W]
        "Pcp (W)",                                                              #Potencia critica [W]
        "tauP (s)",                                                             #Constante temporal de fatiga [s]
        "mu",                                                                   #Coeficiente de fricción [-]
        "vcanon (m/s)",                                                         #Velocidad canónica de referencia [m/s]
        "fuente",                                                               #Fuente bibliografica o de origen
        "version"                                                               #Versión o tipo de sujeto
    ]

    faltantes = [                                                               #Detecta columnas requeridas que no estan en el DataFrame
        columna for columna in columnas_necesarias                              #Recorre cada columna obligatoria
        if columna not in df.columns                                            #Verifica si falta en los encabezados del CSV
    ]

    if faltantes:                                                               #Si falta al menos una columna obligatoria
        raise ValueError(f"Faltan columnas necesarias en el CSV: {faltantes}")  #Detiene la ejecución reportando columnas faltantes

#--------------------------------------------------------------------------#
#--------------------- COMPROBAR CANTIDAD DE SUJETOS ----------------------#
#--------------------------------------------------------------------------#

    if len(df) != 12:                                                                #Verifica que el dataset contenga exactamente 12 registros
        raise ValueError(f"Se esperaban 12 sujetos, pero se encontraron {len(df)}")  #Reporta discrepancia en numero de sujetos

    if df["nombre"].isna().any():                                               #Comprueba si hay celdas vacias/NaN en la columna nombre
        raise ValueError("Hay sujetos sin nombre en el CSV.")                   #Lanza error si algun sujeto carece de nombre

    df["nombre"] = df["nombre"].astype(str).str.strip()                         #Convierte nombres a texto y limpia espacios sobrantes

    if (df["nombre"] == "").any():                                              #Verifica si quedó algun nombre vacio tras limpiar
        raise ValueError("Hay nombres vacios en el CSV.")                       #Lanza error si existe nombre vacio

    if df["nombre"].duplicated().any():                                         #Comprueba si hay nombres duplicados entre los sujetos
        raise ValueError("Hay nombres de sujetos repetidos en el CSV.")         #Lanza error ante identificadores repetidos

#--------------------------------------------------------------------------#
#--------------------- CONVERTIR Y VALIDAD PARAMETROS ---------------------#
#--------------------------------------------------------------------------#

    columnas_numericas = [                                                      #Lista de columnas que deben convertirse a valores numericos
        "m (kg)",                                                               #Masa [kg]
        "h (m)",                                                                #Altura [m]
        "Cd0",                                                                  #Coeficiente de arrastre [-]
        "A (m2)",                                                               #Area frontal [m^2]
        "P0 (W)",                                                               #Potencia inicial [W]
        "Pcp (W)",                                                              #Potencia critica [W]
        "tauP (s)",                                                             #Constante temporal tauP [s]
        "mu",                                                                   #Coeficiente de fricción [-]
        "vcanon (m/s)"                                                          #Velocidad canónica [m/s]
    ]

    for columna in columnas_numericas:                                          #Itera sobre cada columna numerica a validar

        #Permite convertir numeros escritos con coma decimal
        valores = df[columna].astype(str).str.replace(",", ".", regex=False)

        df[columna] = pd.to_numeric(valores, errors="coerce")                   #Convierte a numerico; asigna NaN si no es convertible

        if df[columna].isna().any():                                                 #Verifica si hubo valores no numericos o faltantes
            raise ValueError(f"Hay valores ausentes o no numericos en '{columna}'")  #Lanza error indicando la columna invalida

        if not np.isfinite(df[columna]).all():                                      #Comprueba que todos los valores sean finitos (no inf/-inf)
            raise ValueError(f"Hay valores infinitos o no finitos en '{columna}'")  #Lanza error si se detectan infinitos

#--------------------------------------------------------------------------#
#----------- CONSTRUIR EL DICCIONARIO EN COMUN PARA LAS FASES -------------#
#--------------------------------------------------------------------------#

    sujetos = {}                                                                #Inicializa diccionario final indexado por nombre

    for _, fila in df.iterrows():                                               #Recorre cada fila validada del DataFrame
        nombre = fila["nombre"]                                                 #Extrae nombre del sujeto

        clase = str(fila["clase"]).strip()                                      #Limpia texto de la columna clase
        fuente = str(fila["fuente"]).strip()                                    #Limpia texto de la columna fuente
        version = str(fila["version"]).strip()                                  #Limpia texto de la columna version

        m = float(fila["m (kg)"])                                               #Masa convertida a float [kg]
        h = float(fila["h (m)"])                                                #Altura convertida a float [m]
        cd0 = float(fila["Cd0"])                                                #Coeficiente Cd0 convertido a float [-]
        area = float(fila["A (m2)"])                                            #Area frontal convertida a float [m^2]
        p0 = float(fila["P0 (W)"])                                              #Potencia inicial P0 convertida a float [W]
        pcp = float(fila["Pcp (W)"])                                            #Potencia critica Pcp convertida a float [W]
        tau_p = float(fila["tauP (s)"])                                         #Constante tauP convertida a float [s]
        mu = float(fila["mu"])                                                  #Coeficiente mu convertido a float [-]
        v_canon = float(fila["vcanon (m/s)"])                                   #Velocidad canónica convertida a float [m/s]

        #Clasificación del sujeto segun la información del CSV
        es_real = (                                                             #Evalua si el registro corresponde a un sujeto real
            "real" in version.lower()                                           #Marca real si 'version' contiene 'real'
            or "iaaf" in fuente.lower()                                         #Marca real si 'fuente' proviene de IAAF
            or "wilson" in fuente.lower()                                       #Marca real si 'fuente' proviene de Wilson
            or "lindstedt" in fuente.lower()                                    #Marca real si 'fuente' proviene de Lindstedt
        )

        categoria = "Real" if es_real else "Ficticio"                           #Asigna etiqueta de categoria segun es_real

        #Reserva energetica coherente con tauP = W0' / (P0 - Pcp)
        if p0 > pcp and tau_p > 0.0:                                            #Verifica que exista margen de potencia y tiempo de fatiga positivo
            w0_prime = tau_p * (p0 - pcp)                                       #Calcula reserva energetica inicial W'_0 [J]
        else:                                                                   #Si no hay caida de potencia o tauP <= 0
            w0_prime = 0.0                                                      #Fija reserva energetica inicial en cero [J]

        #Por defecto, el modelo de fatiga se activa para sujetos reales
        usar_fatiga = bool(categoria == "Real" and tau_p > 0.0)

        sujetos[nombre] = {                                                     #Almacena estructura estandarizada para todas las fases
            "nombre": nombre,                                                   #Nombre del sujeto
            "clase": clase,                                                     #Clase morfológica
            "categoria": categoria,                                             #Categoria ("Real" o "Ficticio")
            "fuente": fuente,                                                   #Fuente de datos
            "version": version,                                                 #Versión del registro
            "m": m,                                                             #Masa [kg]
            "h": h,                                                             #Altura [m]
            "Cd0": cd0,                                                         #Coeficiente de arrastre [-]
            "A": area,                                                          #Area frontal [m^2]
            "P0": p0,                                                           #Potencia inicial [W]
            "Pcp": pcp,                                                         #Potencia critica [W]
            "tauP": tau_p,                                                      #Constante temporal tauP [s]
            "W0_prime": w0_prime,                                               #Reserva energetica inicial W'_0 [J]
            "mu": mu,                                                           #Coeficiente de fricción [-]
            "v_canon": v_canon,                                                 #Velocidad canónica [m/s]
            "usar_fatiga": usar_fatiga                                          #Indicador de activación del modelo de fatiga
        }

    if devolver_df:                                                             #Si se solicitó explicitamente retornar tambien el DataFrame
        return df, sujetos                                                      #Devuelve tupla (df, sujetos)

    return sujetos                                                              #Devuelve unicamente el diccionario de sujetos
