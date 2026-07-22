subroutine count_structures(inputfile)
    use xyz
    implicit none

    character(len=200), intent(in) :: inputfile
    integer :: i, natom_local, ios
    character(len=3) :: symbol
    real(8) :: energy_local, x, y, z

    nstruct = 0
    open(unit=10, file=trim(inputfile), status='old')
    open(unit=1000, file='run.log', position="append", status="unknown", action="write")

    do while (.true.)
        read(10, *, end=101) natom_local
        read(10, *, iostat=ios) energy_local
        if (ios /= 0) then
            write(*, *) 'something wrong with energy, the wrong configuration is'
            write(*, *) nstruct
            exit
        end if
        if (nstruct == 0) natom = natom_local
        nstruct = nstruct + 1
        do i = 1, natom
            read(10, *, end=101) symbol, x, y, z
        end do
    end do
101 continue
    close(10)
    write(1000,*) 'Number of atoms:', natom, 'Number of structures:', nstruct
    close(1000)
end subroutine count_structures

subroutine read_all_structures(inputfile)
    use xyz
    implicit none

    character(len=200), intent(in) :: inputfile
    integer :: i, j, tmp, ios

    open(unit=10, file=trim(inputfile), status="old")
    open(unit=1000, file='run.log', position="append", status="unknown", action="write")

    do j = 1, nstruct
        read(10, *, end=102) tmp
        read(10, *, iostat=ios) energy(j)
        do i = 1, natom
            read(10, *, iostat=ios) sym(i,j), coor(:,i,j)
        end do
    end do
102 continue
    close(10)
    write(1000,*) "All configurations have been read successfully."
    close(1000)
    
end subroutine read_all_structures

subroutine eminmax()
    use xyz
    implicit none
    
    character(len=7) :: systmp

    emin = minval(energy)
    emax = maxval(energy)
    open(unit=1000, file='run.log', position="append", status="unknown", action="write")
    write(1000,*) 'emin(hartree) = ', emin, 'emax(hartree) = ', emax

    emin = minval(energy1)
    emax = maxval(energy1)
    
    if (ene_sys == 1) then
        systmp = "ev"
    else if (ene_sys == 2) then
        systmp = "cm"
    else if (ene_sys == 11) then
        systmp = "hartree"
    else if (ene_sys == 22) then
        systmp = "hartree"
    else if (ene_sys == 0) then
        systmp = "hartree"
    else
        systmp = "unknown"
    end if
    
    write(1000,*) 'emin = ', emin, ' ', systmp, ' emax = ', emax, ' ', systmp
    close(1000)
    
end subroutine eminmax

subroutine transfer_config(transfer_file)
    use xyz
    implicit none
    
    character(len=200), intent(in) :: transfer_file
    integer :: i, m

    open(1011, file=trim(transfer_file), status='replace')
    do i = 1, nstruct
        if (valid(i) == 1) then
            write(1011,*) natom
            write(1011,'(E24.16)') energy(i)
            do m = 1, natom
                write(1011,'(A3,3E25.13)') sym(m, i), coor(:,m,i)
            end do
        end if 
    end do
    close(1011)
    
end subroutine transfer_config