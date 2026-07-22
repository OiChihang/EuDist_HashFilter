! ============================================================
! filter_hash.f90 
! ============================================================

module filter_hash_mod
    use xyz
    implicit none

    type :: grid_cell
        integer, allocatable :: struct_ids(:)
        integer :: count
    end type grid_cell

contains

    !--------------------------------------------------------------------------
    ! filter subroutine
    !--------------------------------------------------------------------------
    subroutine vectorfilter_hash()
        implicit none
        
        integer :: i, j, m, nkeep, k, ik
        real(8) :: EuD, delta
        logical :: is_far
        integer, allocatable :: keep(:)
        
        type(grid_cell), allocatable :: grid(:)
        integer :: n_cells, cell_idx
        real(8) :: grid_size
        real(8), parameter :: safety_factor = 1.5d0
        integer, parameter :: n_hash_dims = 3
        integer, allocatable :: hash_keys(:)
        integer :: n_keys
        
        allocate(keep(nstruct))
        keep = 0
        nkeep = 0
        
        ! keep the very beginning point
        do i = 1, nstruct
            if (valid(i) == 1) then
                keep(i) = 1
                nkeep = 1
                exit
            end if
        end do
        
        if (nkeep == 0) then
            deallocate(keep)
            return
        end if
        
        ! hash grid
        grid_size = threshold / sqrt(real(nfeat, 8)) / safety_factor
        call calculate_grid_size(grid_size, n_cells)
        
        allocate(grid(n_cells))
        do i = 1, n_cells
            grid(i)%count = 0
            allocate(grid(i)%struct_ids(0))
        end do
        
        call add_structure_to_grid(grid, n_cells, grid_size, d(:,1), 1, n_hash_dims)
        
        do i = 1, nstruct
            if (valid(i) == 0) cycle
            if (keep(i) == 1) cycle
            
            is_far = .true.
            call get_hash_keys_for_structure(d(:,i), grid_size, n_cells, n_hash_dims, hash_keys, n_keys)
            
            do ik = 1, n_keys
                cell_idx = hash_keys(ik)
                if (cell_idx < 1 .or. cell_idx > n_cells) cycle
                
                do k = 1, grid(cell_idx)%count
                    j = grid(cell_idx)%struct_ids(k)
                    if (j >= i) cycle
                    if (keep(j) == 0) cycle
                    
                    EuD = 0.0d0
                    do m = 1, nfeat
                        delta = d(m,i) - d(m,j)
                        EuD = EuD + delta * delta
                    end do
                    EuD = sqrt(EuD)
                    
                    if (EuD < threshold) then
                        is_far = .false.
                        exit
                    end if
                end do
                if (.not. is_far) exit
            end do
            
            if (allocated(hash_keys)) deallocate(hash_keys)
            
            if (is_far) then
                keep(i) = 1
                nkeep = nkeep + 1
                call add_structure_to_grid(grid, n_cells, grid_size, d(:,i), i, n_hash_dims)
                ! if (mod(nkeep, 100) == 0) then
                !     write(*,*) "Kept structure ", nkeep, " of ", i, " processed"
                ! end if
            end if
        end do
        
        open(unit=99, file=trim(outfile), status='replace')
        do i = 1, nstruct
            if (keep(i) == 1) then
                write(99,*) natom
                write(99,'(E24.16)') energy(i)
                do m = 1, natom
                    write(99,'(A3,3E25.13)') sym(m,i), coor(:,m,i)
                end do
            end if
        end do
        close(99)
        
        open(unit=1000, file='run.log', position="append", status="unknown", action="write")
        write(1000,*) "=== Safe Hash Grid Filtering Results ==="
        write(1000,*) "Feature dimension: ", nfeat
        write(1000,*) "Total structures processed: ", nstruct
        write(1000,*) "Total structures kept: ", nkeep
        write(1000,*) "Threshold (Euclidean distance): ", threshold
        write(1000,*) "Grid size (per dimension): ", grid_size
        write(1000,*) "Number of grid cells: ", n_cells
        write(1000,*) "Hash dimensions used: ", n_hash_dims
        write(1000,*) "Safety factor: ", safety_factor
        write(1000,*) "Compression ratio: ", real(nkeep)/real(max(1, nstruct))
        
        call print_grid_statistics(grid, n_cells, 1000)
        call print_feature_statistics(keep, nkeep, 1000)
        close(1000)
        
        do i = 1, n_cells
            if (allocated(grid(i)%struct_ids)) deallocate(grid(i)%struct_ids)
        end do
        deallocate(grid, keep)
        
    end subroutine vectorfilter_hash

    !--------------------------------------------------------------------------
    ! calculate the size of hash grid 
    !--------------------------------------------------------------------------
    subroutine calculate_grid_size(grid_size, n_cells)
        implicit none
        real(8), intent(in) :: grid_size
        integer, intent(out) :: n_cells
        
        real(8) :: min_val, max_val, range_val
        integer :: i
        
        min_val = huge(min_val)
        max_val = -huge(max_val)
        
        do i = 1, nstruct
            if (d(1,i) < min_val) min_val = d(1,i)
            if (d(1,i) > max_val) max_val = d(1,i)
        end do
        
        range_val = max_val - min_val
        n_cells = max(20, int(range_val / grid_size) + 1)
        n_cells = min(n_cells, 500000)
        n_cells = max(1, n_cells)
        
        open(unit=1000, file='run.log', position="append", status="unknown", action="write")
        write(1000,*) "Feature range (dim 1): ", min_val, " to ", max_val
        write(1000,*) "Grid cells: ", n_cells
        close(1000)
        
    end subroutine calculate_grid_size

    !--------------------------------------------------------------------------
    ! obtain hash keys
    !--------------------------------------------------------------------------
    subroutine get_hash_keys_for_structure(point, grid_size, n_cells, n_hash_dims, hash_keys, n_keys)
        implicit none
        real(8), intent(in) :: point(nfeat)
        real(8), intent(in) :: grid_size
        integer, intent(in) :: n_cells, n_hash_dims
        integer, allocatable, intent(out) :: hash_keys(:)
        integer, intent(out) :: n_keys
        
        integer :: i, base_idx
        integer, allocatable :: temp_keys(:)
        
        allocate(temp_keys(n_hash_dims * 3))
        n_keys = 0
        
        do i = 1, min(n_hash_dims, nfeat)
            base_idx = int(point(i) / grid_size)
            call add_key_to_list(temp_keys, n_keys, get_safe_cell_index(base_idx - 1, n_cells))
            call add_key_to_list(temp_keys, n_keys, get_safe_cell_index(base_idx, n_cells))
            call add_key_to_list(temp_keys, n_keys, get_safe_cell_index(base_idx + 1, n_cells))
        end do
        
        allocate(hash_keys(n_keys))
        hash_keys(1:n_keys) = temp_keys(1:n_keys)
        deallocate(temp_keys)
        
    end subroutine get_hash_keys_for_structure

    !--------------------------------------------------------------------------
    ! index
    !--------------------------------------------------------------------------
    function get_safe_cell_index(raw_index, n_cells) result(safe_index)
        implicit none
        integer, intent(in) :: raw_index, n_cells
        integer :: safe_index
        
        safe_index = raw_index
        do while (safe_index < 1)
            safe_index = safe_index + n_cells
        end do
        do while (safe_index > n_cells)
            safe_index = safe_index - n_cells
        end do
        safe_index = max(1, min(n_cells, safe_index))
        
    end function get_safe_cell_index

    !--------------------------------------------------------------------------
    ! add key 
    !--------------------------------------------------------------------------
    subroutine add_key_to_list(key_list, n_keys, new_key)
        implicit none
        integer, allocatable, intent(inout) :: key_list(:)
        integer, intent(inout) :: n_keys
        integer, intent(in) :: new_key
        
        integer :: i
        logical :: exists
        
        exists = .false.
        do i = 1, n_keys
            if (key_list(i) == new_key) then
                exists = .true.
                exit
            end if
        end do
        
        if (.not. exists) then
            n_keys = n_keys + 1
            if (n_keys > size(key_list)) then
                call resize_integer_array(key_list, n_keys * 2)
            end if
            key_list(n_keys) = new_key
        end if
        
    end subroutine add_key_to_list

    !--------------------------------------------------------------------------
    ! array resize
    !--------------------------------------------------------------------------
    subroutine resize_integer_array(arr, new_size)
        implicit none
        integer, allocatable, intent(inout) :: arr(:)
        integer, intent(in) :: new_size
        
        integer, allocatable :: temp(:)
        integer :: old_size, copy_size
        
        if (.not. allocated(arr)) then
            allocate(arr(new_size))
            return
        end if
        
        old_size = size(arr)
        allocate(temp(old_size))
        temp = arr
        
        deallocate(arr)
        allocate(arr(new_size))
        
        copy_size = min(old_size, new_size)
        arr(1:copy_size) = temp(1:copy_size)
        
        deallocate(temp)
        
    end subroutine resize_integer_array

    !--------------------------------------------------------------------------
    ! structure added
    !--------------------------------------------------------------------------
    subroutine add_structure_to_grid(grid, n_cells, grid_size, point, struct_id, n_hash_dims)
        implicit none
        type(grid_cell), intent(inout) :: grid(:)
        integer, intent(in) :: n_cells, struct_id, n_hash_dims
        real(8), intent(in) :: grid_size, point(nfeat)
        
        integer, allocatable :: hash_keys(:)
        integer :: n_keys, ik, cell_idx
        
        call get_hash_keys_for_structure(point, grid_size, n_cells, n_hash_dims, hash_keys, n_keys)
        
        do ik = 1, n_keys
            cell_idx = hash_keys(ik)
            if (cell_idx >= 1 .and. cell_idx <= n_cells) then
                call add_struct_to_cell(grid(cell_idx), struct_id)
            end if
        end do
        
        if (allocated(hash_keys)) deallocate(hash_keys)
        
    end subroutine add_structure_to_grid

    !--------------------------------------------------------------------------
    ! add struct id
    !--------------------------------------------------------------------------
    subroutine add_struct_to_cell(cell, struct_id)
        implicit none
        type(grid_cell), intent(inout) :: cell
        integer, intent(in) :: struct_id
        
        integer, allocatable :: temp(:)
        integer :: new_size
        
        new_size = cell%count + 1
        allocate(temp(new_size))
        if (cell%count > 0) then
            temp(1:cell%count) = cell%struct_ids(1:cell%count)
        end if
        temp(new_size) = struct_id
        
        if (allocated(cell%struct_ids)) deallocate(cell%struct_ids)
        allocate(cell%struct_ids(new_size))
        cell%struct_ids = temp
        cell%count = new_size
        
        deallocate(temp)
        
    end subroutine add_struct_to_cell

    !--------------------------------------------------------------------------
    ! grid information printing
    !--------------------------------------------------------------------------
    subroutine print_grid_statistics(grid, n_cells, unit_num)
        implicit none
        type(grid_cell), intent(in) :: grid(:)
        integer, intent(in) :: n_cells, unit_num
        
        integer :: i, total_structs, max_count, empty_cells
        real(8) :: avg_count
        
        total_structs = 0
        max_count = 0
        empty_cells = 0
        
        do i = 1, n_cells
            total_structs = total_structs + grid(i)%count
            if (grid(i)%count > max_count) max_count = grid(i)%count
            if (grid(i)%count == 0) empty_cells = empty_cells + 1
        end do
        
        avg_count = real(total_structs) / real(max(1, n_cells))
        
        write(unit_num,*) ""
        write(unit_num,*) "Grid Statistics:"
        write(unit_num,*) "  Total structure references in grid: ", total_structs
        write(unit_num,*) "  Average structures per cell: ", avg_count
        write(unit_num,*) "  Maximum structures in a cell: ", max_count
        write(unit_num,*) "  Empty cells: ", empty_cells
        write(unit_num,*) "  Cell utilization: ", real(n_cells - empty_cells) / real(n_cells) * 100.0, "%"
        
    end subroutine print_grid_statistics

    !--------------------------------------------------------------------------
    ! feature statistics
    !--------------------------------------------------------------------------
    subroutine print_feature_statistics(keep, nkeep, unit_num)
        implicit none
        integer, intent(in) :: keep(nstruct)
        integer, intent(in) :: nkeep
        integer, intent(in) :: unit_num
        
        real(8), allocatable :: selected_features(:,:)
        integer :: i, count
        
        allocate(selected_features(nfeat, nkeep))
        count = 0
        do i = 1, nstruct
            if (keep(i) == 1) then
                count = count + 1
                selected_features(:, count) = d(:, i)
            end if
        end do
        
        write(unit_num,*) ""
        write(unit_num,*) "Feature Space Statistics (selected structures):"
        do i = 1, nfeat
            write(unit_num,'(A,I2,A,E15.6,A,E15.6,A)') "  Feature ", i, ": range [", &
                minval(selected_features(i,:)), ", ", maxval(selected_features(i,:)), "]"
        end do
        
        deallocate(selected_features)
        
    end subroutine print_feature_statistics

end module filter_hash_mod