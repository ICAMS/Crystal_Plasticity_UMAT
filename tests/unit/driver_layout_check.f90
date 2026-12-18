! Prints the driver's point order and element/gauss-point mapping for a test.
! usage: driver_layout_check <n> <shuffled 0|1>
program driver_layout_check
   use driver_layout, only : make_point_order, element_and_gauss_point
   implicit none
   integer :: n, mode, p, noel, npt
   integer, allocatable :: order(:)
   character(len=32) :: arg

   call get_command_argument(1,arg); read(arg,*) n
   call get_command_argument(2,arg); read(arg,*) mode
   allocate(order(n))
   call make_point_order(n,mode == 1,order)
   write(*,'(A,*(1X,I0))') 'order', order
   do p=1,n
      call element_and_gauss_point(p,noel,npt)
      write(*,'(A,3(1X,I0))') 'map', p, noel, npt
   enddo
end program driver_layout_check
