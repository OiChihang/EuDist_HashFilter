! subroutine compute_feature(natom, nstruct, npair, coor, functype, constant, feature)
subroutine compute_feature()
    use xyz
    
    integer :: i,j,k,s
    real(8) :: c, L, dx(3), L1
    c = real(constant, 8)

select case(functype)
case(1)
    !$omp parallel do private(i,j,k,dx,L,L1) schedule(dynamic)
    do s = 1, nstruct
        k = 1
        do j = 1, natom - 1
            do i = j + 1, natom
                dx = coor(:,i,s) - coor(:,j,s)
                L  = sqrt( sum(dx**2) )
                L1 = exp(-L / c)
                feature(k, s) = L1
                k = k + 1
            end do
        end do
    end do
    !$omp end parallel do

case(2)
    !$omp parallel do private(i,j,k,dx,L,L1) schedule(dynamic)
    do s = 1, nstruct
        k = 1
        do j = 1, natom - 1
            do i = j + 1, natom
                dx = coor(:,i,s) - coor(:,j,s)
                L  = sqrt( sum(dx**2) )
                L1 = c / L
                feature(k, s) = L1
                k = k + 1
            end do
        end do
    end do
    !$omp end parallel do

case(3)
    !$omp parallel do private(i,j,k,dx,L,L1) schedule(dynamic)
    do s = 1, nstruct
        k = 1
        do j = 1, natom - 1
            do i = j + 1, natom
                dx = coor(:,i,s) - coor(:,j,s)
                L  = sqrt( sum(dx**2) )
                L1 = c * L
                feature(k, s) = L1
                k = k + 1
            end do
        end do
    end do
    !$omp end parallel do
end select

end subroutine compute_feature