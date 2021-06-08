!> \file
!! Calculates nitrification.
!> @author A. Asaadi
!!


subroutine nitrific(il1, il2, spinfast, zbotw, tbar, thliq, thice, thpor, & ! In
                    THFC, fcancmx, delzw, sort, isand, ipeatland, & ! In
                    psisat, bi,   & ! In
                    nh4_mass, no3_mass, & ! In/Out
                    solctempavg, nitrifveg, no_nitveg, n2o_nitveg) ! Out


  use classicParams, only : ilg, ignd, icc, iccp1, mu_nit, topt_nit, &
                            nitdenitdpth, mu_no_nit, mu_n2o_nit, &
                            ctempfts, tanhq10, abar, ntolerance

  implicit none


  integer,intent(in) :: il1         !< il1=1
  integer,intent(in) :: il2         !< il2=ilg (no. of grid cells in latitude circle)
  integer,intent(in) :: spinfast    !< spinup factor for soil carbon & nitrogen pools.
  integer,intent(in),dimension(icc) :: sort        !< index for correspondence between 9 pfts and the 12 values in parameters vectors
  integer,intent(in),dimension(ilg) :: ipeatland   !< Peatland flag: 0 = not a peatland, 1= bog, 2 = fen
  integer,intent(in),dimension(ilg,ignd) :: isand  !< flag for bedrock or ice in a soil layer
  real,intent(in),dimension(ilg,ignd) :: tbar      !< soil temperature, k
  real,intent(in),dimension(ilg,ignd) :: thliq     !< liquid moisture content of soil layers \f$[m^3 m^{-3} ]\f$
  real,intent(in),dimension(ilg,ignd) :: thice     !< frozen soil moisture content of soil layers
  real,intent(in),dimension(ilg,ignd) :: thpor     !< soil total porosity \f$(cm^3 cm^{-3})\f$ - daily average
  real,intent(in),dimension(ilg,ignd) :: THFC      !< field capacity soil moisture content \f$[m^3 m^{-3} ]\f$
  real,intent(in),dimension(ilg,icc)  :: fcancmx   !< max. fractional coverage of ctem's 9 pfts, but this can be
  real,intent(in),dimension(ilg,ignd) :: zbotw     !< bottom of soil layers
  real,intent(in),dimension(ilg,ignd) :: delzw     !< thicknesses of the soil layers
  real,intent(in),dimension(ilg,ignd) :: psisat         !< saturation matric potential
  real,intent(in),dimension(ilg,ignd) :: bi              !< parameter b of clapp and hornberger

  real,intent(inout),dimension(ilg,iccp1) :: nh4_mass  !< ammonium (NH4+) pool for individual 9 pfts + bare (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,iccp1) :: no3_mass  !< nitrate (NO3-) pool for individual 9 pfts + bare (\f$g N/m^2\f$)

  real,intent(out),dimension(ilg,iccp1) :: nitrifveg   !< nitrification flux from nh4_mass to no3_mass pool (\f$g N/m^2 day\f$) for individual PFTs + bare
  real,intent(out),dimension(ilg,iccp1) :: no_nitveg   !< nitrification-induced NO loss for individual 9 pfts + bare (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,iccp1) :: n2o_nitveg  !< nitrification-induced N2O loss for individual 9 pfts + bare (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,iccp1) :: solctempavg !< soil carbon pool temperature (K) averaged over the soil layers above nitdenitdpth

  ! local variables
  integer :: i, j, k
  integer,dimension(ignd) :: ntsl            !< number of upper soil layers to be averaged
  real,dimension(ilg,iccp1) :: soilcq10      !< temperature dependent Q10 function in the form of a hyperbolic tan function
  real,dimension(ilg,ignd) :: scmotrm        !< soil carbon moisture term
  real,dimension(ilg,iccp1) :: tempq10s      !< soil temperature used in the Q10 function (C)
  real,dimension(ilg,iccp1) :: fnit_t        !< function of soil temperature: fnit(T)=Q10**((T-20)/10)
  real,dimension(ilg) :: fnit_sw             !< function of soil water content averaged over the soil layers above nitdenitdpth
  real,dimension(ilg,ignd) :: psi            !< matric potential
  real,dimension(ilg,iccp1) :: no3_mass_in   !< incoming nitrate (NO3-) pool before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,iccp1) :: nh4_mass_in   !< incoming ammonium (NH4+) pool before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,iccp1,ignd) :: fracarb  !< fraction of carbon in each soil layer for individual pfts + bare ground
  real :: zcarbon
  real :: zcarb_g
  real :: fcoeff , temp

  !
  temp = 0.0

  do i = il1,il2
      ntsl(i) = 0
      do k = 1,ignd
         scmotrm(i,k) = 0.0
      end do ! loop 105
  end do ! loop 100
  !
  do i = il1,il2
    do j = 1,iccp1
       nitrifveg(i,j) = 0.0
       no_nitveg(i,j) = 0.0
       n2o_nitveg(i,j) = 0.0
       solctempavg(i,j) = 0.0
       tempq10s(i,j) = 0.0
       soilcq10(i,j) = 0.0
       no3_mass_in(i,j) = 0.0
       nh4_mass_in(i,j) = 0.0
       do k = 1,ignd
         fracarb(i,j,k) = 0.0
       end do ! loop 120
    end do ! loop 115
  end do ! loop 110

  !> **A.** Find in which layer does the nitdenitdpth (currently 0.5 m) lies
  do k = 1,ignd-1
    do i = il1,il2
      if (nitdenitdpth > zbotw(i,k) .and. nitdenitdpth <= zbotw(i,k+1)) ntsl(i) = k
    end do ! loop 140
  end do ! loop 130

  !> **B.** Find soil temperature averaged over the soil layers above and including nitdenitdpth (\f$T_{0.5m}\f$)
  !! and weighing soil temperature by \f$ exp(-3Z) \f$ like it is done for several other soil
  !! quantities. This is based on the assumption that all soil biological processes happen near
  !! the surface so more weight is allocated to near surface layers.
  do j = 1,icc
   do i = il1,il2
      if (fcancmx(i,j) > 0.0) then
        zcarbon = 3.0 / abar(sort(j))
        zcarb_g = 0.0
        do k = 1,ignd
          zcarb_g = zcarb_g + delzw(i,k)
        end do
        zcarbon = min(zcarbon,zcarb_g)
        fcoeff = exp( - abar(sort(j)) * zcarbon)
        fracarb(i,j,1) = 1.0 - (exp(- abar(sort(j)) * zbotw(i,1)) - fcoeff) &
                                / (1.0 - fcoeff)
        do k = 2,ignd
          if (zcarbon <= zbotw(i,k) - delzw(i,k) + 0.0001) then
             fracarb(i,j,k) = 0.0
          else if (zcarbon <= zbotw(i,k)) then
             fracarb(i,j,k) = (exp(- abar(sort(j)) * zbotw(i,k) - delzw(i,k)) - &
                               exp(- abar(sort(j)) * zcarbon)) &
                               / (1. - exp(-abar(sort(j))*zcarbon))
          else
             fracarb(i,j,k) = (exp(- abar(sort(j)) * zbotw(i,k) - delzw(i,k))- &
                               exp(- abar(sort(j)) * zbotw(i,k))) &
                               / (1. - exp(-abar(sort(j))*zcarbon))
          end if
        end do ! loop 170
        solctempavg(i,j) = sum(tbar(i,1:ntsl(i)) * fracarb(i,j,1:ntsl(i))) &
                           / sum(fracarb(i,j,1:ntsl(i)))
      else
        solctempavg(i,j) = sum(tbar(i,1:ntsl(i))) / ntsl(i)
      end if
   end do ! loop 160
  end do ! loop 150

  do i = il1,il2
       solctempavg(i,iccp1) = sum(tbar(i,1:ntsl(i))) / ntsl(i)
  end do ! loop 180

  !> **C.** Use the averaged soil temperature found in Step B (\f$T_{0.5m}\f$) to calculate the soil temperature function
  !! that modulates nitrification.<br>
  !! \f$ f_{T} = Q_{10}^{(T_{0.5m}-20.)/10.} \f$ <br>
  !! where \f$ Q_{10}\f$ itself is found as a function of temperature following CTEM's logic used in the
  !! heterotrophic respiration module. <br>
  !! \f$ Q_{10}=1.44 +  0.56(tanh(0.075(46-T_{0.5m})))\f$ .
 
  do j = 1,iccp1
     do i = il1,il2
        tempq10s(i,j) = solctempavg(i,j) - 273.16
        soilcq10(i,j) = tanhq10(1) + tanhq10(2) * (tanh(tanhq10(3) * (tanhq10(4) - tempq10s(i,j))))
        fnit_t(i,j) = soilcq10(i,j)**((tempq10s(i,j) - topt_nit) / 10.)
     end do ! loop 200
  end do ! loop 190

  !> **D.** Find the soil moisture function \f$ f_{\psi} \f$ which is based on matric potential \f$ (\psi) \f$ for each soil layer similar to
  !! what is done for the heterotrophic respiration for soil carbon respiration. 
  !! (see equation 21 in Asaadi and Arora (2021); https://doi.org/10.5194/bg-2020-147)
  do k = 1, ignd
     do i = il1, il2

        if (isand(i,k) == -3 .or. isand(i,k) == -4) then
           scmotrm (i,k) = 0.2
           psi (i,k) = 10000.0 ! set to large number so that ltrmoscl becomes 0.2
        else ! i.e., sand.ne.-3 or -4
           if (ipeatland(i) > 0) then
             if (thliq(i,k) + thice(i,k) + 0.01 < thpor(i,k) .and. tbar(i,k) < 273.16) then
                psi(i,k) = 0.001
             else if ( thice(i,k) > thpor(i,k) ) then
                psi(i,k) = 0.001   !set to saturation
             else
                psi(i,k) = psisat(i,k) * (thliq(i,k) / (thpor(i,k) - thice(i,k)))**(-bi(i,k))
             end if
           else
           ! the 0.005 below prevents division by 0.
                psi(i,k) = psisat(i,k) * (thliq(i,k) / (thpor(i,k) + 0.005 - thice(i,k)))**(-bi(i,k))
           end if

           if (psi(i,k) >= 10000.0) then
              scmotrm(i,k) = 0.2
           else if( psi(i,k) < 10000.0 .and.  psi(i,k) > 6.0 ) then
              scmotrm(i,k) = 1.0 - 0.8 * ( (log10(psi(i,k)) - log10(6.0)) / (log10(10000.0) - log10(6.0)) )
           else if( psi(i,k) <= 6.0 .and. psi(i,k) >= 4.0 ) then
              scmotrm(i,k) = 1.0
           else if( psi(i,k) < 4.0 .and. psi(i,k) > psisat(i,k) )then
              scmotrm(i,k) = 1.0 - 0.5 * ( (log10(4.0) - log10(psi(i,k))) /(log10(4.0) - log10(psisat(i,k))) )
           else if( psi(i,k) <= psisat(i,k) ) then
              scmotrm(i,k) = 0.5
           end if

           scmotrm(i,k)= max(0.2,min(1.0,scmotrm(i,k)))

        end if ! sand.eq.-3 or -4

     end do ! loop 220
  end do ! loop 210

  
  !> **E.** Find average soil moisture function \f$ f_{\psi, avg} \f$ for layers above and including nitdenitdpth (0.5m)
  do i = il1,il2
       fnit_sw(i) = sum(scmotrm(i,1:ntsl(i))) / ntsl(i)
  end do ! loop 230

  !> **F.** Find nitrification flux (\f$ I_{NO3}\f$) and the associated NO (\f$ I_{NO}\f$) and N2O (\f$ I_{N2O}\f$) losses
  !! 
  !!\f$ I_{NO3} = \eta \ f(T_{0.5m}) \ f_{\psi,avg} \ N_{NH4}    \f$ 
  !! where \f$ N_{NH4} \f$ is the NH4 pool size, \f$ \eta \f$ is the nitrification coefficient (1/day).
  !!
  !! \f$ I_{NO}\f$ and \f$ I_{N2O}\f$ are calculated as a fraction of (\f$ I_{NO3}\f$)
  do i = il1,il2
    do j = 1,icc

      nitrifveg(i,j) = mu_nit * fnit_t(i,j) * fnit_sw(i)*nh4_mass(i,j)  !total nitrifcation

      if (nitrifveg(i,j) < 0.0) then
         write(*,*)'nitrifveg lt zero at i=',i,' for pft=',j
         write(*,*)'nitrifveg = ',nitrifveg(i,j)
         call errorHandler('nitrification', - 1)
      end if

      no_nitveg(i,j) = mu_no_nit * nitrifveg(i,j)    ! NO loss
      n2o_nitveg(i,j) = mu_n2o_nit * nitrifveg(i,j)  ! N2O loss

      nitrifveg(i,j) = nitrifveg(i,j) - no_nitveg(i,j) - n2o_nitveg(i,j)  !net nitrifcation after losses

    end do ! loop 250

    ! bare gorund
    nitrifveg(i,iccp1) = min(max(mu_nit * fnit_t(i,iccp1) * fnit_sw(i) &
                             * nh4_mass(i,iccp1), 0.0), nh4_mass(i,iccp1))
    no_nitveg(i,iccp1) = mu_no_nit * nitrifveg(i,iccp1)
    n2o_nitveg(i,iccp1) = mu_n2o_nit * nitrifveg(i,iccp1)
    nitrifveg(i,iccp1) = nitrifveg(i,iccp1) - no_nitveg(i,iccp1) - n2o_nitveg(i,iccp1)

  end do ! loop 240

  !> **E.** Update pools and check mass conservation
  do j = 1,iccp1
   do i = il1,il2

      no3_mass_in(i,j) = no3_mass(i,j) !to check the balance
      nh4_mass_in(i,j) = nh4_mass(i,j) !to check the balance
      nh4_mass(i,j) = nh4_mass(i,j) - real(spinfast) * &
                      (nitrifveg(i,j) + no_nitveg(i,j) + n2o_nitveg(i,j))
      no3_mass(i,j) = no3_mass(i,j) + real(spinfast) * nitrifveg(i,j)

      !! Adjusting outfluxes to prevent -ve nh4_mass(i,j)
      if (nh4_mass(i,j) < 0.0) then
          write(*,*)'nh4_mass lt zero in nitrification.f90 at i=',i,' for pft=',j
          write(*,*)'nh4_mass(i,j)  = ',nh4_mass(i,j)
          write(*,*)'nitrifveg(i,j) = ',nitrifveg(i,j)
          write(*,*)'no_nitveg(i,j) = ',no_nitveg(i,j)
          write(*,*)'n2o_nitveg(i,j)= ',n2o_nitveg(i,j)
          write(*,*)'adjusting outfluxes to prevent negative nh4_mass(i,j)'
          temp = real(spinfast) * (nitrifveg(i,j) + no_nitveg(i,j) + n2o_nitveg(i,j))
          nitrifveg(i,j) = nitrifveg(i,j) - nitrifveg(i,j) &
                           * abs(nh4_mass(i,j) / temp)
          no_nitveg(i,j) = no_nitveg(i,j) - no_nitveg(i,j) &
                           * abs(nh4_mass(i,j) / temp)
          n2o_nitveg(i,j) = n2o_nitveg(i,j) - n2o_nitveg(i,j) &
                            * abs(nh4_mass(i,j) / temp)
          nh4_mass(i,j) = 0.0
          temp = 0.0
      end if

      !! Checking mass conservation for nh4_mass(i,j)
      if ( (nh4_mass_in(i,j) - nh4_mass(i,j) - real(spinfast) *  &
           (nitrifveg(i,j) + no_nitveg(i,j) + n2o_nitveg(i,j)))  &
                            > ntolerance .and. spinfast == 1) then
           write(*,*)'imbalance in ammonium pool in nitrification &
                      subroutine at (i)=',i,'pft=',j  !j=10 is bareground
           call errorHandler('nitrification', - 2)
      end if

      if (no3_mass(i,j) < 0.0) then
          write(*,*)'no3_mass lt zero in nitrification.f90 at i=',i,' for pft=',j
          write(*,*)'no3_mass(i,j)  = ',no3_mass(i,j)
          write(*,*)'nitrifveg(i,j) = ',nitrifveg(i,j)
          call errorHandler('nitrification', - 3)
      end if

      !! Checking mass conservation for no3_mass(i,j)
      if ( (no3_mass_in(i,j) - no3_mass(i,j) + real(spinfast) * nitrifveg(i,j)) &
                                           > ntolerance .and. spinfast == 1) then
           write(*,*)'imbalance in nitrate pool in nitrification &
                      subroutine at (i)=',i,'pft=',j  !j=10 is bareground
           call errorHandler('nitrification', - 4)
      end if

   end do ! loop 270
  end do ! loop 260

  return
end subroutine nitrific
