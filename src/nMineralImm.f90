!> \file
!! Calculates the N mineralization and immobilization
!> @author A. Asaadi
!!

subroutine nmineralimm(il1, il2, spinfast, soilcmas, c2nveg_litr, c2nveg_humus, & ! In
                       ltrestep, screstep, litrmass, co2conc, & ! In
                       nlitrmass, soilnmas, nh4_mass, no3_mass, & ! In/Out
                       nmineralveg_litr, nmineralveg_humus, nimmobilveg_nh4, & ! Out
                       nimmobilveg_no3) ! Out

  use classicParams, only : ilg, ignd, icc, iccp1, ctempfts, ntolerance, &
                            const_c2n_humus, initial_c2n

  implicit none

  integer,intent(in) :: il1       !< il1=1
  integer,intent(in) :: il2       !< il2=ilg (no. of grid cells in latitude circle)
  integer,intent(in) :: spinfast  !< spinup factor for soil carbon & nitrogen pools
  real,intent(in),dimension(ilg,iccp1) :: ltrestep       !< litter C respiration rate for individual PFTs + bare (\f$kg C/m^2 day\f$)
  real,intent(in),dimension(ilg,iccp1) :: screstep       !< soil C respiration rate for individual PFTs + bare (\f$kg C/m^2 day\f$)
  real,intent(in),dimension(ilg,iccp1) :: c2nveg_litr    !< simulated C:N ratio for litter mass (\f$g C/g N\f$)
  real,intent(in),dimension(ilg,iccp1) :: c2nveg_humus   !< simulated C:N ratio for humus mass (\f$g C/g N\f$)
  real,intent(in),dimension(ilg,iccp1) :: soilcmas       !< soil C mass for individual PFTs + bare (\f$kg C/m^2\f$)
  real,intent(in),dimension(ilg,iccp1) :: litrmass       !< litter C mass for individual PFTs + bare (\f$kg c/m^2\f$)
  real,intent(in),dimension(ilg) :: co2conc              !< atmospheric CO2 concentration in ppm

  real,intent(out),dimension(ilg,iccp1) :: nmineralveg_litr  !< N mineralization from litter pool (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,iccp1) :: nmineralveg_humus !< N mineralization from organic soil pool (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,iccp1) :: nimmobilveg_nh4   !< N immobilization from NH4+ pool to soilnmas (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,iccp1) :: nimmobilveg_no3   !< N immobilization from NO3- pool to soilnmas (\f$g N/m^2 day\f$)

  real,intent(inout),dimension(ilg,iccp1) :: nlitrmass       !< litter nitrogen mass for individual PFTs + bare (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,iccp1) :: soilnmas        !< soil organic nitrogen mass for individual PFTs + bare (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,iccp1) :: nh4_mass        !< ammonium (NH4+) mass for individual PFTs + bare (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,iccp1) :: no3_mass        !< nitrate (NO3-) mass for individual PFTs + bare (\f$g N/m^2\f$)

  ! local variables
  integer :: i, j
  character(8) :: pftkind
  real :: frac_of_nh4, frac_of_no3 !<fractions of NH4+ & NO3-
  real :: temp,scale_factor
  real,dimension(ilg,iccp1)   :: nlitrmass_in    !< incoming litter nitrogen mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,iccp1)   :: soilnmas_in     !< incoming soil organic nitrogen mass before being uptaded (\f$g N/m^2\f$)
  real,dimension(ilg,iccp1)   :: nh4_mass_in     !< incoming ammonium (NH4+) pool before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,iccp1)   :: no3_mass_in     !< incoming nitrate (NO3-) pool before being updated (\f$g N/m^2\f$)

  !
  temp = 0.0
  scale_factor = 0.0
  frac_of_nh4 = 0.0
  frac_of_no3 = 0.0

  do i = il1,il2
     do j = 1,iccp1
        nmineralveg_litr(i,j) = 0.0
        nmineralveg_humus(i,j) = 0.0
        nimmobilveg_nh4(i,j) = 0.0
        nimmobilveg_no3(i,j) = 0.0
        nlitrmass_in(i,j) = 0.0
        soilnmas_in(i,j) = 0.0
        nh4_mass_in(i,j) = 0.0
        no3_mass_in(i,j) = 0.0
    end do ! loop 110
  end do ! loop 100

  !> Mineralization from N litter and humus pools to NH4+ pool is calculated using
  !! C loss through heterotrophic respiration.

  do i = il1,il2
     do j = 1,iccp1

        if (nlitrmass(i,j) /= 0.0) nmineralveg_litr(i,j) = 1000.*ltrestep(i,j) / &
                                   (1000. * litrmass(i,j) / nlitrmass(i,j))

        if (soilnmas(i,j) /= 0.0) nmineralveg_humus(i,j) = 1000. * screstep(i,j) / &
                                  (1000. * soilcmas(i,j) / soilnmas(i,j))

        ! The following two lines might not be needed when the N cycle is completed
        ! and all the fluxes/pools are adjusted
        nmineralveg_litr(i,j) = min(nmineralveg_litr(i,j), nlitrmass(i,j))
        nmineralveg_humus(i,j) = min(nmineralveg_humus(i,j), soilnmas(i,j))

        if (nmineralveg_litr(i,j) < 0.0)then
            write(*,*)'nmineralveg_litr lt zero at i=',i,' for pft=',j
            write(*,*)'nmineralveg_litr(i,j) = ',nmineralveg_litr(i,j)
            call errorHandler('nmineralization', - 1)
        end if
        if (nmineralveg_humus(i,j) < 0.0)then
            write(*,*)'nmineralveg_humus lt zero at i=',i,' for pft=',j
            write(*,*)'nmineralveg_humus(i,j) = ',nmineralveg_humus(i,j)
            call errorHandler('nmineralization', - 2)
        end if

     end do ! loop 130
  end do ! loop 120

  !> N immobilization from NH4+ & NO3- pools to soil organic pool is calculated using
  !!  organic soil C mass.
  do i = il1,il2
     do j = 1,iccp1

        if (nh4_mass(i,j)+no3_mass(i,j) /= 0.0) then
            frac_of_nh4 = nh4_mass(i,j) / (nh4_mass(i,j) + no3_mass(i,j))
            frac_of_no3 = no3_mass(i,j) / (nh4_mass(i,j) + no3_mass(i,j))

            ! We let the C:N ratio of the humus pool to increase slightly above the constant value of 13.
            ! The increase in humus pool's C:N ratio under elevated co2 cocentration has been mentioned
            ! in other studies as well (e.g., Luo et al., 2006).
            ! As we have learnt from our co2-only runs, this adjustment will prevent too much reduction
            ! seen in the NH4+ pool which leads to reduction in N uptake by plant despite the increase
            ! seen in the plant N demand under elevated co2.

            if (nlitrmass(i,j) /= 0.0) then
               scale_factor= 1.0 !(c2nveg_litr(i,j)/52.)**0.05
            else
               scale_factor= 1.0
            end if

            nimmobilveg_nh4(i,j) = ((1000. * soilcmas(i,j) / (const_c2n_humus * scale_factor)) &
                                   - soilnmas(i,j)) * frac_of_nh4
            nimmobilveg_no3(i,j) = ((1000. * soilcmas(i,j) / (const_c2n_humus * scale_factor)) &
                                   - soilnmas(i,j)) * frac_of_no3

            nimmobilveg_nh4(i,j) = max (nimmobilveg_nh4(i,j), 0.0)
            nimmobilveg_no3(i,j) = max (nimmobilveg_no3(i,j), 0.0)

            ! Prevent negative pools when spinfast > 1
            if (nimmobilveg_nh4(i,j).gt.(nmineralveg_litr(i,j)+nmineralveg_humus(i,j)) ) then
               nimmobilveg_nh4(i,j) = min(nimmobilveg_nh4(i,j),nh4_mass(i,j)/real(spinfast))
            end if
            nimmobilveg_no3(i,j) = min(nimmobilveg_no3(i,j),no3_mass(i,j)/real(spinfast))

        end if
        temp = 0.0
     end do ! loop 150
  end do ! loop 140


  !> Updating pools and checking the mass conservation

  do j = 1,iccp1
     do i = il1,il2

       nh4_mass_in(i,j) = nh4_mass(i,j)  !to check the balance
       no3_mass_in(i,j) = no3_mass(i,j)
       nlitrmass_in(i,j)= nlitrmass(i,j)
       soilnmas_in(i,j) = soilnmas(i,j)

       !! 1) nh4_mass
       nh4_mass(i,j)= nh4_mass(i,j) + real(spinfast) * (nmineralveg_litr(i,j) &
                               + nmineralveg_humus(i,j) - nimmobilveg_nh4(i,j))

       if (spinfast > 1 .and. nh4_mass(i,j) < 0.0 .and. &
           abs(nh4_mass(i,j)) < 1.E-15) nh4_mass(i,j) = 0.0

       !! Adjusting outfluxes to prevent negative nh4_mass(i,j)
       if (nh4_mass(i,j) < 0.0) then
          write(*,*)'nh4_mass lt zero in nMineralImm.f90 at i=',i,' for pft=',j
          ! write(*,*)'nh4_mass(i,j)         = ',nh4_mass(i,j)
          ! write(*,*)'nmineralveg_litr(i,j) = ',nmineralveg_litr(i,j)
          ! write(*,*)'nmineralveg_humus(i,j)= ',nmineralveg_humus(i,j)
          ! write(*,*)'nimmobilveg_nh4(i,j)  = ',nimmobilveg_nh4(i,j)
          write(*,*)'adjusting outfluxes to prevent negative nh4_mass(i,j)'
          temp = real(spinfast) * nimmobilveg_nh4(i,j)
          nimmobilveg_nh4(i,j) = nimmobilveg_nh4(i,j) - nimmobilveg_nh4(i,j) &
                                 * abs(nh4_mass(i,j) / temp)
          nh4_mass(i,j) = 0.0
          temp = 0.0
       end if

      !! Checking mass conservation for nh4_mass(i,j)
       if ((nh4_mass_in(i,j) - nh4_mass(i,j) + nmineralveg_litr(i,j)   &
          + nmineralveg_humus(i,j) - nimmobilveg_nh4(i,j)) &
          > ntolerance .and. spinfast == 1 ) then
          write(*,*)'imbalance in nh4_mass pool at (i)=',i,'pft=',j
          call errorHandler('nmineralization', - 3)
       end if

       !! 2) no3_mass
       no3_mass(i,j) = no3_mass(i,j) - real(spinfast) * nimmobilveg_no3(i,j)

       if (spinfast > 1 .and. no3_mass(i,j) < 0.0 .and. &
           abs(no3_mass(i,j)) < 1.E-15) no3_mass(i,j) = 0.0

       !! Adjusting outfluxes to prevent negative no3_mass(i,j)
       if (no3_mass(i,j) < 0.0) then
          write(*,*)'no3_mass lt zero in nMineralImm.f90 at i=',i,' for pft=',j
          ! write(*,*)'no3_mass        = ',no3_mass(i,j)
          ! write(*,*)'nimmobilveg_no3 = ',nimmobilveg_no3(i,j)
          write(*,*)'adjusting outfluxes to prevent negative no3_mass(i,j)'
          temp = real(spinfast) * nimmobilveg_no3(i,j)
          nimmobilveg_no3(i,j) = nimmobilveg_no3(i,j) - nimmobilveg_no3(i,j) &
                                 * abs(no3_mass(i,j) / temp)
          no3_mass(i,j) = 0.0
          temp = 0.0
       end if

       !! Checking mass conservation for no3_mass(i,j)
       if ((no3_mass_in(i,j) - no3_mass(i,j) - nimmobilveg_no3(i,j)) &
                                > ntolerance .and. spinfast == 1) then
          write(*,*)'imbalance in no3_mass pool at (i)=',i,'pft=',j
          call errorHandler('nmineralization', - 4)
       end if


       !! 3) nlitrmass
       nlitrmass(i,j) = nlitrmass(i,j) - nmineralveg_litr(i,j)

       if (spinfast > 1 .and. nlitrmass(i,j) < 0.0 .and. &
           abs(nlitrmass(i,j)) < 1.E-15) nlitrmass(i,j) = 0.0

      !! Adjusting outfluxes to prevent -ve nlitrmass(i,j)
      if (nlitrmass(i,j) .lt. 0.0) then
         write(*,*)'nlitrmass lt zero in nMineralImm.f90 at i=',i,' for pft=',j
         ! write(*,*)'nlitrmass(i,j)        = ',nlitrmass(i,j)
         ! write(*,*)'nmineralveg_litr(i,j) = ',nmineralveg_litr(i,j)
         write(*,*)'adjusting outfluxes to prevent negative nlitrmass(i,j)'
         temp = nmineralveg_litr(i,j)
         nmineralveg_litr(i,j) = nmineralveg_litr(i,j) - nmineralveg_litr(i,j) &
                                 * abs(nlitrmass(i,j) / temp)
         nlitrmass(i,j) = 0.0
         temp = 0.0
      end if

      !! Checking mass conservation for nlitrmass(i,j)
      if ((nlitrmass_in(i,j) - nlitrmass(i,j) - nmineralveg_litr(i,j)) &
                                 > ntolerance .and. spinfast == 1 ) then
         write(*,*)'imbalance in nlitrmass pool at (i)=',i,'pft=',j
         call errorHandler('nmineralization', - 5)
      end if

      !! 4) soilnmas
      soilnmas(i,j) = soilnmas(i,j) + real(spinfast) * (- nmineralveg_humus(i,j) &
                                    + nimmobilveg_nh4(i,j) + nimmobilveg_no3(i,j))

      if (spinfast > 1 .and. soilnmas(i,j) < 0.0 .and. &
         abs(soilnmas(i,j)) < 1.E-15) soilnmas(i,j) = 0.0

      !! Adjusting outfluxes to prevent negative soilnmas(i,j)
      if (soilnmas(i,j) < 0.0) then
         write(*,*)'soilnmas lt zero in nMineralImm.f90 at i=',i,' for pft=',j
         ! write(*,*)'soilnmas(i,j)         = ',soilnmas(i,j)
         ! write(*,*)'nmineralveg_humus(i,j)= ',nmineralveg_humus(i,j)
         ! write(*,*)'nimmobilveg_nh4(i,j)  = ',nimmobilveg_nh4(i,j)
         ! write(*,*)'nimmobilveg_no3(i,j)  = ',nimmobilveg_no3(i,j)
         write(*,*)'adjusting outfluxes to prevent negative soilnmas(i,j)'
         temp = real(spinfast) * nmineralveg_humus(i,j)
         nmineralveg_humus(i,j) = nmineralveg_humus(i,j) - nmineralveg_humus(i,j) &
                                  * abs(soilnmas(i,j) / temp)
         soilnmas(i,j) = 0.0
         temp = 0.0
      end if

      !! Checking mass conservation for soilnmas(i,j)
      if ((soilnmas_in(i,j) - soilnmas(i,j) - nmineralveg_humus(i,j) &
          + nimmobilveg_nh4(i,j) + nimmobilveg_no3(i,j)) &
          > ntolerance .and. spinfast == 1 ) then
         write(*,*)'imbalance in soilnmas pool at (i)=',i,'pft=',j
         call errorHandler('nmineralization', - 6)
      end if

     end do ! loop 170
  end do ! loop 160

  return
end subroutine nmineralimm
