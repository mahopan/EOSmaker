      include 'sfho_frdm_composition_module.f'

      program extract_x4li
      use sfho_frdm_composition_module
      implicit none

      double precision, dimension(kmax) :: naz, xaz
      double precision :: xn, xp, nn, np
      integer :: i, j, k, inuc, ili4
      
      ! X4Li array for all grid points (T=81, Ye=60, nb=326)
      ! We skip ye=0 (j=0), only j=1..60
      double precision :: x4li_grid(81, 60, 326)
      
      call compdata_readin
      
      ! Find 4Li index (A=4, Z=3)
      ili4 = -1
      do inuc = 1, kmax
        if (az(inuc,1) .eq. 4 .and. az(inuc,2) .eq. 3) then
          ili4 = inuc
          write(*,*) "Found 4Li at nucleus index:", ili4
        endif
      enddo
      
      if (ili4 < 0) then
        write(*,*) "ERROR: 4Li not found in composition table!"
        stop
      endif
      
      write(*,*) "Extracting X4Li for all grid points..."
      write(*,*) "Grid: T=81, Ye=60 (1..60), nb=326"
      
      x4li_grid = 0.0d0
      
      do i = 1, 81  ! temperature
        if (mod(i,10) .eq. 0) write(*,*) "  T index:", i, "/ 81"
        do j = 1, 60  ! ye (skip j=0)
          do k = 1, 326  ! density
            call sub_dist_grid(i, j, k, xaz, xn, xp, naz, nn, np)
            x4li_grid(i, j, k) = xaz(ili4)
          enddo
        enddo
      enddo
      
      ! Write as binary
      open(unit=20, file='x4li_grid.bin', form='unformatted',
     & status='replace')
      write(20) x4li_grid
      close(20)
      
      write(*,*) "Done! Written to x4li_grid.bin"
      write(*,*) "X4Li range:", minval(x4li_grid), maxval(x4li_grid)
      
      ! Sample values
      write(*,*) "Sample (T=1,Ye=1,nb=1):", x4li_grid(1,1,1)
      write(*,*) "Sample (T=40,Ye=30,nb=163):", x4li_grid(40,30,163)
      write(*,*) "Sample (T=81,Ye=60,nb=326):", x4li_grid(81,60,326)
      
      end program extract_x4li
