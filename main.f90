program main
    use stiff_mod
    implicit none

    call integrate_rosenbrock('rosen.dat')
    call integrate_precor('precor.dat')

    print '(A)', 'Готово. Записаны файлы: rosen.dat, precor.dat'
end program main