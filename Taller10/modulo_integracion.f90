
module integracion
  implicit none

contains

!!!! SUBRUTINA DE LA REGLA COMPUESTA DEL TRAPECIO !!!!
  subroutine trapecio(y, h, n, s)
    integer, intent(in)  :: n                                                   !numero de puntos
    real(8), intent(in)  :: y(n)                                                !valores de la funcion de puntos
    real(8), intent(in)  :: h                                                   !tamaño del paso
    real(8), intent(out) :: s                                                   !integral
    integer :: i                                                                !contador arbitrario

    s = 0.5d0 * (y(1)+y(n))                                                     !sumar extremos divididos entre 2

    do i = 2, n-1                                                               !suma de puntos intermedios
      s = s + y(i)
    end do

    s = s*h                                                                     !producto de la suma acumulada por el ciclo y el paso total
  end subroutine trapecio

!!!! SUBRUTINA DE LA REGLA COMPUESTA DE SIMPSON 1/3 !!!!
  subroutine simpson(y, h, n, s)
    integer, intent(in)  :: n                                                   !numero de puntos (debe ser impar)
    real(8), intent(in)  :: y(n)                                                !valores de la funcion de puntos
    real(8), intent(in)  :: h                                                   !tamaño del paso
    real(8), intent(out) :: s                                                   !integral
    integer :: i                                                                !contador arbitrario
    real(8) :: suma_par, suma_impar                                             !suma de puntos pares e impares

    suma_par = 0.0d0
    suma_impar = 0.0d0

    do i = 2, n-1, 2                                                            !suma de puntos pares por un ciclo do
      suma_par = suma_par + y(i)
    end do

    do i = 3, n-2, 2                                                            !suma de puntos impares por un ciclo impar
      suma_impar = suma_impar + y(i)
    end do

    s = (h/3.0d0) * (y(1)+y(n) + 4.0d0 * suma_par + 2.0d0 * suma_impar)         !formula completa de simpson
  end subroutine simpson

end module integracion
