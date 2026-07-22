module xyz
    implicit none
    character(len=200)            :: infile, outfile, tranfile
    character(len=3), allocatable :: sym(:,:)
    real(8), allocatable          :: energy(:), coor(:,:,:), energy1(:)
    real(8), allocatable          :: feature(:,:), d(:,:), r(:), p(:)
    real(8)                       :: threshold
    real(8)                       :: enelow, eneupp, emin, emax, autrans
    real(8), parameter            :: au2ev = 2.721138505d1, au2cm = 2.194746314d5
    integer, allocatable          :: valid(:)
    integer, parameter            :: nfeat = 17
    integer                       :: natom, nstruct, npair
    integer                       :: ene_sys, whether_interest_energy
    integer                       :: functype, constant

end module xyz