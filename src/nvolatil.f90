!> \file
!! Calculates NH3 (ammonia) volatilization from the NH4+ (ammonium) pool.
!> @author A. Asaadi

subroutine volatilnh3(il1, il2, spinfast, tbar, CFLUX_GA, USTARBS_GA, & ! In
                      soilPH, thliq, delzw, & ! In
                      nh4_mass, & ! In/Out
                      nvolveg) ! Out

  use classicParams, only : ilg, ignd, icc, ctempfts, iccp1, &
                            nh3atm, nvol_coeff, ntolerance

  implicit none

  integer,intent(in) :: il1       !< il1=1
  integer,intent(in) :: il2       !< il2=ilg (no. of grid cells in latitude circle)
  integer,intent(in) :: spinfast  !< spinup factor for soil carbon & nitrogen pools
  real,dimension(ilg,ignd),intent(in) :: tbar          !< soil temperature, k
  real,dimension(ilg),intent(in) :: soilPH             !< soil PH at its first 4.5 cm layer, should be multiplied by 0.1
  real,dimension(ilg),intent(in) :: CFLUX_GA           !< aerodynamic conductance (\f$[m s^{-1} ]\f$), inverse of boundary layer aerodynamic resistance (ra)
  real,dimension(ilg),intent(in) :: USTARBS_GA         !< friction velocity \f$[m s^{-1} ]\f$
  real,dimension(ilg,ignd),intent(in) :: thliq         !< liquid moisture content of soil layers \f$[m^3 m^{-3} ]\f$
  real,dimension(ilg,ignd),intent(in) :: delzw         !< thicknesses of the soil layers (m)
  real,dimension(ilg,iccp1),intent(inout) :: nh4_mass  !< ammonium (NH4+) pool for individual 9 pfts + bare (\f$g N/m^2\f$)
  real,dimension(ilg,iccp1),intent(out) :: nvolveg     !< nitrogen volatilization loss from the nh4_mass pool (\f$g N/m^2s\f$)

  ! local variables
  integer :: i, j
  real :: temp
  real,dimension(ilg,iccp1) :: nh3l         !< concentration of NH3 at the soil surface (\f$g N m^{-3}\f$)
  real,dimension(ilg,iccp1) :: chi          !< concentration of NH3 at the soil/plant-air interface (\f$g N m^{-3}\f$)
  real,dimension(ilg) :: rb                 !< resistance of the laminar boundary layer (\f$sm^-1\f$)
  real,dimension(ilg) :: ra                 !< aerodynamic resistance of the turbulent boundary layer (\f$sm^-1\f$)
  real,dimension(ilg) :: soilw              !< water content in the soil top layer (\f$m\f$)
  real,dimension(ilg) :: KH                 !< Henry's law contstant for NH3, following Riddick et al. (2016)
  real,dimension(ilg) :: KNH4               !< Dissociation equilibrium contstant for NH4(aq) (\f$mol/litre\f$), following Riddick et al. (2016)
  real,dimension(ilg) :: D                  !< temporary dimensionless variable
  real,dimension(ilg,iccp1) :: nh3g         !< NH3 concentration at the soil surface (\f$g N m^{-3}\f$)
  real,dimension(ilg,iccp1) :: nh4_mass_in  !< incoming ammonium (NH4+) pool before getting updated (\f$g N/m^2\f$)
  !
  temp = 0.0


  !> **A.** Calculate \f$ K_{H} \f$ (Henry’s law constant), \f$ K_{NH4} \f$ (dissociation
  !!  equilibrium constant for aqueous NH3), and the denominator term \f$ D=1+ K_{H} + [H^{+}] (K_{H}/K_{NH4}) \f$ 
  !! (see equation 29, 30 in Asaadi and Arora (2021); https://doi.org/10.5194/bg-2020-147)


  do i = il1,il2
     soilw(i) = thliq(i,1) * delzw(i,1) !water in the 1st soil layer (m)
     KH(i) = 4.59 * tbar(i,1)*exp(4092.* ( (1./tbar(i,1)) - (1./298.15) ) ) !dimensionless
     KNH4(i) = 5.67*1.E-10*exp(-6286.*((1. / tbar(i,1)) - (1. / 298.15)))   !(mol/litre)
     D(i) = 1.0 + KH(i) + 10.**(- soilPH(i)) * (KH(i) / KNH4(i)) !dimensionless denominator
     do j = 1,iccp1
        nvolveg(i,j) = 0.0
        nh4_mass_in(i,j) = 0.0
     end do ! loop 90
  end do ! loop 80

  do j = 1,iccp1
   do i = il1,il2

      !> **B.** Find \f$ r_{b} = 6.2 u_{*}^{-0.67} \f$, boundary layer resistance (s/m) as a function of friction velocity
      !! \f$ u_{*} \f$ (m/s). The aerodynamic resistance \f$ r_{a}\f$ (m/s) comes from CLASS.  
      !! (see equation 28 in Asaadi and Arora (2021); https://doi.org/10.5194/bg-2020-147)
      rb(i) = 6.2 * USTARBS_GA(i)**(-0.67)
      ra(i) = CFLUX_GA(i)**(-1.)

      !!--- Riddick et al. (2016)'s formulation:
      !! 0.259 = integral(exp(-3Z),0,0.1) / integral(exp(-3Z),0,infinity) which finds
      !! fraction of NH4_mass in top 0.1 m given its assumed expotential distribution.
      !! NH3 losses from fertilizers can be reduced substantially by placing or incorporating
      !! the fertilizer deeper into soil. Similar to Vira et al. (2019), the effect of incorporation
      !! is simulated by reducing the fertilizer N available for volatilization.

      !> **C.** Find \f$ \chi = 0.259 N_{NH4} / D \f$ <br> \f$ \chi\f$ is the NH4 concentration (g/m3) at the surface of top soil layer
      !! as a function of D found above, NH4 pool size, and the multipler 0.259 (which is equal to
      !! fraction of NH4 pool size in the top 0.1 m soil layer asssuming NH4 is exponentially 
      !! distributed along the soil depth following \f$ exp(-3Z)\f$ where Z is the soil depth. 


      !nh3g(i,j) = (0.259*nh4_mass(i,j)/soilw(i))/D(i) !(g.N/m3)
      nh3g(i,j) = 0.259*nh4_mass(i,j)/D(i) !(g.N/m3)

      !> **D.** Finally, find NH3 emissions as follows ... <br>
      !! \f$ V_{NH4} = \nu. 86400. (\chi - [NH_{3,a}]) (1/(r_a{} + r_{b})) \f$ <br>
      !! where \f$\nu\f$ is a coefficient less than 1 to account for the fact that some of the
      !! ammonia is captured by plants, \f$ [NH_{3,a}]\f$ is the specified atmospheric NH3
      !! concentration (\f$ 0.3 \times 10^{-6} \f$ g/m2), and 86400 converts flux units from gN/m2.s to gN/m2.day
  

      if (ra(i) + rb(i) > 0.0) then
        nvolveg(i,j) = (nh3g(i,j) - nh3atm) * (1. / (ra(i) + rb(i))) * 86400. !(g.N/m2.day)
        nvolveg(i,j) = nvol_coeff * (1.0 - 0.7) * nvolveg(i,j) !fcapture=0.7 following Table A1 of Riddick et al. (2016)
        nvolveg(i,j) = min(max(nvolveg(i,j), 0.), nh4_mass(i,j))
      else
        nvolveg(i,j) = 0.0
      end if

      !Updating pools and checking the mass conservation
      nh4_mass_in(i,j) = nh4_mass(i,j)  !to check the balance
      nh4_mass(i,j) = nh4_mass(i,j) - real(spinfast) * nvolveg(i,j)

      ! Adjusting outfluxes to prevent negative nh4_mass(i,j)
      if (nh4_mass(i,j) < 0.0) then
          write(*,*)'nh4_mass lt zero in nvolatil.f90 at i=',i,' for pft=',j,''
          write(*,*)'nh4_mass(i,j) = ',nh4_mass(i,j)
          write(*,*)'nvolveg(i,j)  = ',nvolveg(i,j)
          write(*,*)'adjusting nvolveg(i,j) outflux to prevent -ve nh4_mass(i,j)'
          temp = real(spinfast) * nvolveg(i,j)
          nvolveg(i,j) = nvolveg(i,j) - nvolveg(i,j) * abs(nh4_mass(i,j)) / temp
          nh4_mass(i,j) = 0.0
          temp = 0.0
      end if

      ! Checking mass conservation for nh4_mass(i,j)
      if ( (nh4_mass_in(i,j) - nh4_mass(i,j) - real(spinfast) * nvolveg(i,j)) &
                                         > ntolerance .and. spinfast == 1) then
           write(*,*)'imbalance in NH4+ pool at (i)=',i,'pft=',j  !j=10 is bareground
           call errorHandler('nvolatil', - 1)
      end if

  end do ! loop 110
 end do ! loop 100

  return
end subroutine volatilnh3
