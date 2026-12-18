! Point order and element / integration-point layout of the fake UMAT driver.
module driver_layout
   implicit none
   private
   public :: make_point_order, element_and_gauss_point, load_amount, temperature_at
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

   ! Load amount after `step` of `nsteps` increments. cycles <= 0: monotonic ramp to
   ! total_strain. cycles > 0: triangular wave 0 -> +1 -> -1 -> 0 per cycle, times total_strain.
   function load_amount(total_strain,cycles,step,nsteps) result(amount)
      real(8), intent(in) :: total_strain, cycles
      integer, intent(in) :: step, nsteps
      real(8) :: amount
      real(8) :: phase

      if (cycles <= 0.d0) then
         amount = total_strain*dble(step)/dble(nsteps)
         return
      endif
      phase = cycles*dble(step)/dble(nsteps)
      phase = phase - floor(phase)
      if (phase < 0.25d0) then
         amount = total_strain*4.d0*phase
      else if (phase < 0.75d0) then
         amount = total_strain*(2.d0 - 4.d0*phase)
      else
         amount = total_strain*(4.d0*phase - 4.d0)
      endif
   end function load_amount

   ! Temperature after `step` of `nsteps` increments of a linear ramp from temp0 to temp_end.
   ! The UMAT receives temperature_at(step-1) as TEMP and the difference as DTEMP.
   function temperature_at(temp0,temp_end,step,nsteps) result(temp)
      real(8), intent(in) :: temp0, temp_end
      integer, intent(in) :: step, nsteps
      real(8) :: temp

      temp = temp0 + (temp_end - temp0)*dble(step)/dble(nsteps)
   end function temperature_at

end module driver_layout
