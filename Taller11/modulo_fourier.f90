
module fourier
  implicit none

contains

  subroutine matriz_dft(n, w)                                                   !genera la matriz de fourier W de dimensiones nxn
    integer, intent(in) :: n                                                    !variable de entrada (dimension n escalar)
    complex(8), intent(out) :: w(n,n)                                           !variable de salida (arreglo de dimensiones nxn)
    real(8), parameter :: pi = 4.0d0*atan(1.0d0)                                !constante de pi
    real(8) :: angulo                                                           !variable para el angulo en radianes
    integer :: j, k, exponente_mod                                              !variables para los indices (0,n-1)

    do k = 1 , n
      do j = 1, n
        exponente_mod = mod((j-1)*(k-1), n)                                     !operacion del residuo m mod n, manteniendolo en el rango (0,n-1)
        angulo = -2.0d0 * pi * real(exponente_mod,8) / real(n,8)                !calcular la fase en radianes
        w(j,k) = cmplx(cos(angulo),sin(angulo),kind=8)                         !aplicar identidad de euler construyendo el numero complejo
      end do
    end do

  end subroutine matriz_dft


  subroutine dft(n, x, xf)                                                      !calcular transformada directa X=Wx
    integer, intent(in) :: n                                                    !variable de entrada (cantidad de muestras de señal)
    complex(8), intent(in) :: x(n)                                              !variable de entrada (vector de tamaño n con muestras del dominio)
    complex(8), intent(out) :: xf(n)                                            !variable de salida (vector de tamaño n para guardar coeficientes)
    complex(8), allocatable :: w(:,:)                                           !arreglo de dimensiones nxn para la matriz de fourier

    allocate(w(n,n))                                                            !asignar memoria para la matriz de fourier
    call matriz_dft(n,w)                                                        !calcular la matriz de fourier llamando la subrutina anterior
    xf = matmul(w,x)                                                            !calcular transformada directa (multiplicar matriz)
    deallocate(w)                                                               !libera memoria reservada

  end subroutine dft


  subroutine idft(n, xf, x)                                                     !calcular transformada inversa x= 1/n*W^H  * X
    integer, intent(in) :: n                                                    !variable de entrada (dimension de los datos)
    complex(8), intent(in) :: xf(n)                                             !variable de entrada (vector de coeficientes complejos)
    complex(8), intent(out) :: x(n)                                             !variable de salida (vector donde estaran la señal reconstruida)
    complex(8), allocatable :: w(:,:)                                           !arreglo de dimensiones nxn para la matriz de fourier

    allocate(w(n,n))                                                            !asignar memoria para la matriz de fourier
    call matriz_dft(n,w)                                                        !rellenar la matriz de fourier W
    x = matmul(conjg(transpose(w)),xf) / real(n,8)                              !calcular matriz transpuesta conjugada y dividir por n
    deallocate(w)                                                               !libera memoria reservada

  end subroutine idft


end module fourier
