! Point order and element / integration-point layout of the fake UMAT driver.
module driver_layout
   implicit none
   private
   public :: make_point_order, element_and_gauss_point
   integer, parameter :: gauss_points_per_element = 8   ! matches Tngp in src/umat.f
contains

   ! natural: order(i) = i. shuffled: deterministic Fisher-Yates permutation of 1..n
   ! driven by the Park-Miller generator, so every position can move.
   subroutine make_point_order(n,shuffled,order)
      integer, intent(in) :: n
      logical, intent(in) :: shuffled
      integer, intent(out) :: order(n)
      integer(8) :: state
      integer :: i, j, swap

      do i=1,n
         order(i) = i
      enddo
      if (.not. shuffled) return
      state = 12345_8
      do i=n,2,-1
         state = mod(48271_8*state,2147483647_8)
         j = 1 + int(mod(state,int(i,8)))
         swap = order(i)
         order(i) = order(j)
         order(j) = swap
      enddo
   end subroutine make_point_order

   ! Spread points over elements and integration points like a C3D8 mesh, so that
   ! NOEL and NPT both vary. Valid for point ids up to Tnel*Tngp (8000*8).
   subroutine element_and_gauss_point(point_id,noel,npt)
      integer, intent(in) :: point_id
      integer, intent(out) :: noel, npt

      noel = (point_id-1)/gauss_points_per_element + 1
      npt = mod(point_id-1,gauss_points_per_element) + 1
   end subroutine element_and_gauss_point

end module driver_layout
