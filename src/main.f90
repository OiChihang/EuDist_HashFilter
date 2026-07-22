! ================================================================================================== !
! This routine screens proximal molecular and system configurations.
! Fourier-Invariant (FI) polynomials are deployed to treat identical indistinguishable particles,
! while hash-grid spatial partitioning is leveraged to mitigate overall computational complexity.
! author: Chihang YEN                                                          
! time: Jul-2026                                                          
! ================================================================================================== !

program eudistance_filter
    use omp_lib
    ! use xyz
    use filter_hash_mod
    implicit none
    external :: count_structures, read_all_structures
    external :: eminmax, transfer_config
    external :: compute_feature, fi_feat

    ! parameters input reading
    open(unit=11, file="aparameter", status="old", action="read")
    read(11, *) infile
    read(11, *) outfile
    read(11, *) threshold
    ! Euclidean Distance / L2 Distance
    read(11, *) ene_sys
    ! 1: au2ev, 2: au2cm, 0: au
    ! 11:ev2au, 22:cm2au
    read(11, *) whether_interest_energy
    ! 1: yes, 0: no
    read(11, *) enelow
    read(11, *) eneupp
    ! enelow and eneupp should in the system of transfered energy system
    ! instead of the original system, normally hartree (a.u.)
    read(11, *) functype
    ! 1: Exponential function, 2: Fractional functions, 3: linear functions(normally, c=1)
    read(11, *) constant
    close(11)
    
    !! preparing dataset
    !  select by energy
    call count_structures(infile)
    npair = natom*(natom - 1)/2

    allocate(energy(nstruct))
    allocate(coor(3, natom, nstruct))
    allocate(sym(natom, nstruct))
    allocate(energy1(nstruct))
    allocate(valid(nstruct))

    ! read xyz of configurations and energies
    call read_all_structures(infile)

    ! unit transfer
    if (ene_sys == 1) then
        autrans = au2ev           ! ab initio (hv) --> eV (pes)
    else if (ene_sys == 2) then
        autrans = au2cm
    else if (ene_sys == 11) then
        autrans = 1.0d0/au2ev
    else if (ene_sys == 22) then
        autrans = 1.0d0/au2cm
    else if (ene_sys == 0) then
        autrans = 1.0d0
    end if
    emin = minval(energy)
    energy1(:) = (energy(:) - emin) * autrans

    ! finding configurations with interesting energy area.
    call eminmax()
    valid = 1
    if (whether_interest_energy == 1) then
        valid = merge(1, 0, energy1 >= enelow .and. energy1 <= eneupp)
    end if
    
    tranfile = 'fort.1011'
    call transfer_config(tranfile)
    deallocate(coor, sym, energy, valid, energy1)

    ! read the transation file
    call count_structures(tranfile)
    npair = natom*(natom - 1)/2
    allocate(energy(nstruct))
    allocate(coor(3, natom, nstruct))
    allocate(sym(natom, nstruct))
    allocate(valid(nstruct))
    allocate(feature(npair, nstruct))
    
    call read_all_structures(tranfile)

    ! feature(r_ij(npair,1) for every configurations) and D consider the indistinguishable atoms
    ! with fundamental invariant polynomials.
    call compute_feature()
    call fi_feat()

    valid(:) = 1
    call vectorfilter_hash()

    deallocate(coor, sym, energy, valid, feature)
    if (allocated(D)) deallocate(D)
    write(*,*) "Done"
end program