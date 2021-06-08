!> \file
!! Calculates NH3 (ammonia) volatilization from the NH4+ (ammonium) pool.
!> @author A. Asaadi
!!
!! Of the various forms of nitrogen in soil, only NO3- can be leached to deep layers, or out of the soil,
!! in appreciable amounts. Leaching occurs when the nitrogen in the soil solution percolates below the root zone.
!! Here, leaching has been calculated as \f$nleachveg(i,j)=nleach_coeff*ROFB(i)*no3_mass(i,j)\f$ (gN/m2s)
!! where ROFB is base flow from the bottom of soil column.


subroutine leaching(il1, il2, spinfast, ROFB, & ! In
                    no3_mass, & ! In/Out
                    nleachveg) ! Out


  use classicParams, only : ilg, ignd, icc, iccp1, &
                            ctempfts, nleach_coeff, &
                            ntolerance

  implicit none

  integer,intent(in) :: il1       !< il1=1
  integer,intent(in) :: il2       !< il2=ilg (no. of grid cells in latitude circle)
  integer,intent(in) :: spinfast  !< spinup factor for soil carbon & nitrogen pools.
  real,intent(in),dimension(ilg) :: ROFB                !< base flow from bottom of soil column \f$[kg m^{-2} s^{-1} ]\f$
  real,intent(inout),dimension(ilg,iccp1) :: no3_mass   !< nitrate mass for individual 9 pfts + bare (\f$g N/m^2\f$)
  real,intent(out),dimension(ilg,iccp1)   :: nleachveg  !< nitrogen leaching from nitrate pool (\f$g N/m^2s\f$)

  ! local variables
  integer :: i, j
  real :: temp
  real,dimension(ilg,iccp1) :: no3_mass_in  !< incoming nitarte (NO3-) pool before getting updated (\f$g N/m^2\f$)


  do j = 1,iccp1
    do i = il1,il2
      nleachveg(i,j) = 0.0
      no3_mass_in(i,j) = 0.0
    end do ! loop 120
  end do ! loop 110

  do j = 1,iccp1
     do i = il1,il2

        nleachveg(i,j) = nleach_coeff * ROFB(i) * 86400. * no3_mass(i,j) !ROFB converted to Kg/m2.day

        if (nleachveg(i,j) .lt. 0.0) then
           write(*,*)'nleachveg lt zero at i=',i,' for pft=',j
           write(*,*)'nleachveg = ',nleachveg(i,j)
           call errorHandler('nleach', - 1)
        end if

        !> Updating pools and checking the mass conservation
        no3_mass_in(i,j) = no3_mass(i,j) !to check the balance
        no3_mass(i,j) = no3_mass(i,j) - real(spinfast) * nleachveg(i,j)

        !! Adjusting outfluxes to prevent negative no3_mass(i,j)
        if (no3_mass(i,j) .lt. 0.0) then
           write(*,*)'no3_mass lt zero in nleach.f90 at i=',i,' for pft=',j
           write(*,*)'no3_mass(i,j)  = ',no3_mass(i,j)
           write(*,*)'nleachveg(i,j) = ',nleachveg(i,j)
           write(*,*)'adjusting outfluxes to prevent negative no3_mass(i,j)'
           temp = real(spinfast) * nleachveg(i,j)
           nleachveg(i,j) = nleachveg(i,j) - nleachveg(i,j) &
                            * abs(no3_mass(i,j) / temp)
           no3_mass(i,j)  = 0.0
           temp = 0.0
        end if !for no3_mass(i,j)

        !! Checking mass conservation for no3_mass(i,j)
        if ( (no3_mass_in(i,j) - no3_mass(i,j) - nleachveg(i,j)) >  ntolerance  &
                                                        .and. spinfast == 1) then
           write(*,*)'imbalance in nitrate pool in nitrogen leaching &
                      subroutine at (i)=',i,'pft=',j  !j=10 is bareground
           call errorHandler('nleach', - 2)
        end if

     end do ! loop 140
  end do ! loop 130

  return
end subroutine leaching
