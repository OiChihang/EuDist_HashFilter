subroutine fi_feat()
    use xyz
    integer :: i

    !! modify the size of arrays
    allocate (r(npair))
    allocate (p(nfeat))
    allocate (D(nfeat, nstruct))

    do i = 1, nstruct
        r(:) = feature(:,i)

! START CODING HERE MATCHING YOUR MOLECULE.


! END CODING HERE.

        D(:,i) = p(:)
    end do

    deallocate (r,p)
end subroutine