!> \file
!! Calculates N humification flux from N litter pool to N humus pool.
!> @author A. Asaadi
!!

subroutine nhumific(il1, il2, sort, fcancmx, spinfast, humtrsvg, & ! In
                    c2nveg_litr, & ! In
                    nlitrmass, soilnmas, & ! In/Out
                    nhumtrsveg) ! Out


  use classicParams, only : ilg, ignd, icc, iccp1, ctempfts, &
                            deltat, ntolerance

  implicit none

  integer,intent(in) :: il1            !< il1=1
  integer,intent(in) :: il2            !< il2=ilg (no. of grid cells in latitude circle)
  integer,intent(in) :: spinfast       !< spinup factor for soil carbon & nitrogen pools
  integer,intent(in),dimension(icc) :: sort            !< index for correspondence between 9 pfts and the 12 values in parameters vectors
  real,intent(in),dimension(ilg,icc) :: fcancmx        !< max. fractional coverage of ctem's 9 pfts
  real,intent(in),dimension(ilg,iccp1) :: humtrsvg     !< c humification rate individual PFTs + bare (\f$kg c/m^2\f$)
  real,intent(in),dimension(ilg,iccp1) :: c2nveg_litr  !< simulated C:N ratio for litter mass (\f$g C/g N\f$)

  real,intent(out),dimension(ilg,iccp1) :: nhumtrsveg  !< N humification for individual PFTs + bare (\f$g N/m^2 day\f$)

  real,intent(inout),dimension(ilg,iccp1) :: nlitrmass !< N litter mass for individual PFTs + bare (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,iccp1) :: soilnmas  !< N soil organic mass for individual PFTs + bare (\f$g N/m^2\f$)

  ! local variables
  integer :: i, j
  real :: temp
  character(8) :: pftkind
  real,dimension(ilg,iccp1) :: nlitrmass_in !< incoming N litter mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,iccp1) :: soilnmas_in  !< incoming N soil organic mass before being updated (\f$g N/m^2\f$)

  !
 temp = 0.0

  do i = il1,il2
     do j = 1,iccp1
      nhumtrsveg(i,j) = 0.0
      nlitrmass_in(i,j) = 0.0
      soilnmas_in(i,j) = 0.0
     end do ! loop 110
  end do ! loop 100

  !> N humification is calculated based on its counterpart in carbon cycle.
  do j = 1,icc
     do i = il1,il2

      if (nlitrmass(i,j) /= 0.0 .and. fcancmx(i,j) > 0.0 .and. &
                                   c2nveg_litr(i,j) /= 0.0) then
         nhumtrsveg(i,j) = humtrsvg(i,j) * (deltat/963.62) &
                           * 1000. / c2nveg_litr(i,j)
         nhumtrsveg(i,j) = max(0.0, min(nhumtrsveg(i,j) , nlitrmass(i,j)))
      endif

     end do ! loop 130
  end do ! loop 120

  !! bare ground
  do i = il1,il2
   if (nlitrmass(i,iccp1) /= 0.0 .and. c2nveg_litr(i,iccp1) /= 0.0) then
      nhumtrsveg(i,iccp1) = humtrsvg(i,iccp1) / c2nveg_litr(i,iccp1)
      nhumtrsveg(i,iccp1) = max(0.0, min(nhumtrsveg(i,iccp1) , nlitrmass(i,iccp1)))
   endif
  end do ! loop 135

  !> Updating pools and checking the mass conservation
  do j = 1,iccp1
     do i = il1,il2

      nlitrmass_in(i,j) = nlitrmass(i,j) ! to check the balance
      soilnmas_in(i,j) = soilnmas(i,j)  ! to check the balance

      !! 1) nlitrmass

      nlitrmass(i,j)= nlitrmass(i,j) - nhumtrsveg(i,j)

      !! Adjusting outfluxes to prevent negative nlitrmass(i,j)
      if (nlitrmass(i,j) < 0.0) then
         write(*,*)'nlitrmass lt zero in nhumific.f90 at i=',i,' for pft=',j
         ! write(*,*)'nlitrmass(i,j)  = ',nlitrmass(i,j)
         ! write(*,*)'nhumtrsveg(i,j) = ',nhumtrsveg(i,j)
         write(*,*)'adjusting outfluxes to prevent negative nlitrmass(i,j)'
         temp = nhumtrsveg(i,j)
         nhumtrsveg(i,j) = nhumtrsveg(i,j) - nhumtrsveg(i,j) &
                           * abs(nlitrmass(i,j) / temp)
         nlitrmass(i,j) = 0.0
         temp = 0.0
      end if

      !! Checking mass conservation for nlitrmass(i,j)
      if ((nlitrmass_in(i,j) - nlitrmass(i,j) - nhumtrsveg(i,j)) &
                            > ntolerance .and. spinfast == 1) then
         write(*,*)'imbalance in nlitrmass pool at (i)=',i,'pft=',j
         call errorHandler('nhumific', - 1)
      end if


      !! 2) soilnmas

      soilnmas(i,j) = soilnmas(i,j) + real(spinfast) * nhumtrsveg(i,j)

      if (soilnmas(i,j) < 0.0) then
         write(*,*)'soilnmas lt zero in nhumific.f90 at i=',i,' for pft=',j
         ! write(*,*)'soilnmas(i,j)  = ',soilnmas(i,j)
         ! write(*,*)'nhumtrsveg(i,j) = ',nhumtrsveg(i,j)
         call errorHandler('nhumific', - 2)
      end if

      !checking mass conservation for soilnmas(i,j)
      if ((soilnmas_in(i,j) - soilnmas(i,j) + nhumtrsveg(i,j)) &
                         > ntolerance .and. spinfast == 1 ) then
         write(*,*)'imbalance in soilnmas pool at (i)=',i,'pft=',j
         call errorHandler('nhumific', - 3)
      end if

    end do ! loop 150
  end do ! loop 140

  return
end subroutine nhumific
