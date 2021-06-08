!> \file
!! Calculates plant nitrogen demand and uptake.
!> @author Ali Asaadi
!!


subroutine nuptake(il1, il2, spinfast, sort, fcancmx, zbotw, delzw, & ! In
                   thliq, rootdpth, QFC, ntchlveg, ntchsveg, ntchrveg, gleafmas, & ! In
                   stemmass, rootmass, ngleafmas, nstemmass, lfstatus, iday, & ! In
                   afrleaf_redu_nh, afrleaf_redu_sh, & ! In
                   nrootmass, nh4_mass, no3_mass, & ! In/Out
                   ndemandveg_l_npp, ndemandveg_s_npp, ndemandveg_r_npp, & !Out
                   ndemandveg_wp_npp, ndemandveg_wp, nuptakeveg_p_nh4, & !Out
                   nuptakeveg_p_no3, nuptakeveg_a_actl_nh4, nuptakeveg_a_actl_no3, & !Out
                   nuptakeveg_nh4, nuptakeveg_no3) !Out


  use classicParams, only : ilg, ignd, icc, iccp1, ican, ctempfts, ntolerance, &
                            coeff_a, b_nh4, b_no3, kphalf, c2n_lmax, c2n_smax, &
                            c2n_rmax, c2n_lmin, c2n_smin, c2n_rmin, coeff_p_nh4, &
                            coeff_p_no3, zero, classpfts, reindexPFTs, deltat

  implicit none

  integer :: il1             !< il1=1
  integer :: il2             !< il2=ilg (no. of grid cells in latitude circle)
  integer,intent(in) :: iday            !< day of year
  integer,intent(in) :: spinfast        !< spinup factor for soil carbon & nitrogen pools
  integer,intent(in),dimension(icc) :: sort             !< index for correspondence between 9 pfts and the 12 values in parameters vectors
  integer,intent(in),dimension(ilg,icc) :: lfstatus     !< integer indicating leaf status or mode (max. growth=1, normal growth=2, fall=3, no leaves=4)
  real,intent(in),dimension(ilg,icc) :: ntchlveg        !< net change in gleaf biomass after auto. resp. & allocation (\f$kg C/m^2 day\f$)
  real,intent(in),dimension(ilg,icc) :: ntchsveg        !< net change in stem biomass after auto. resp. & allocation (\f$kg C/m^2 day\f$)
  real,intent(in),dimension(ilg,icc) :: ntchrveg        !< net change in root biomass after auto. resp. & allocation (\f$kg C/m^2 day\f$)
  real,intent(in),dimension(ilg,icc) :: fcancmx         !< max. fractional coverage of ctem's 9 pfts
  real,intent(in),dimension(ilg,ignd) :: delzw          !< thicknesses of the soil layers (m)
  real,intent(in),dimension(ilg,ignd) :: thliq          !< liquid moisture content of soil layers \f$[m^3 m^{-3} ]\f$
  real,intent(in),dimension(ilg,ignd) :: zbotw          !< bottom of soil layers
  real,intent(in),dimension(ilg,ignd) :: QFC            !< water removed from soil layers by transpiration \f$[kg m^{-2} s^{-1}]\f$
  real,intent(in),dimension(ilg,icc) :: rootdpth        !< 99% soil rooting depth (m)
  real,intent(in),dimension(ilg,icc) :: gleafmas        !< green leaf carbon mass for individual PFTs (\f$kg C/m^2\f$)
  real,intent(in),dimension(ilg,icc) :: stemmass        !< stem carbon mass for individual PFTs (\f$kg C/m^2\f$)
  real,intent(in),dimension(ilg,icc) :: rootmass        !< root carbon mass for individual PFTs (\f$kg C/m^2\f$)
  real,intent(in),dimension(ilg,icc) :: ngleafmas       !< green leaf nitrogen mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(in),dimension(ilg,icc) :: nstemmass       !< stem nitrogen mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(in),dimension(ilg,icc) :: nrootmass       !< root nitrogen mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(in),dimension(ilg) :: afrleaf_redu_nh     !< coeff. for reducing afrleaf after summer solstice in northern hemisphere
  real,intent(in),dimension(ilg) :: afrleaf_redu_sh     !< coeff. for reducing afrleaf after summer solstice in southern hemisphere

  real,intent(inout),dimension(ilg,iccp1) :: nh4_mass   !< ammonium (NH4+) mass for individual PFTs + bare (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,iccp1) :: no3_mass   !< nitrate (NO3-) mass for individual PFTs + bare (\f$g N/m^2\f$)

  real,intent(out),dimension(ilg,icc) :: ndemandveg_l_npp       !< leaf nitrogen demand for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: ndemandveg_s_npp       !< stem nitrogen demand for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: ndemandveg_r_npp       !< root nitrogen demand for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: ndemandveg_wp          !< whole plant pool-based nitrogen demand for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: ndemandveg_wp_npp      !< whole plant npp-based nitrogen demand for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nuptakeveg_nh4         !< total nh4+ uptake for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nuptakeveg_no3         !< total no3- uptake for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nuptakeveg_p_nh4       !< passive nh4+ uptake for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nuptakeveg_p_no3       !< passive no3- uptake for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nuptakeveg_a_actl_nh4  !< actual active nh4+ uptake for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nuptakeveg_a_actl_no3  !< actual active no3- uptake for individual PFTs (\f$g N/m^2 day\f$)

  ! local variables
  integer :: i, j, k, m
  character(8) :: pftkind
  real :: temp, temp_nh4, temp_no3, temp_mineral
  real :: total_nuptake_p, total_nuptake_a_ptnl
  real :: temp_s, temp_r, diff
  real,dimension(ilg,icc) :: qfc_rz                 !< water removed from rooting zone soil layers by transpiration \f$[g m^{-2} day^{-1}]\f$
  real,dimension(ilg,icc) :: rootzw                 !< water content in rooting zone (\f$g/m2\f$)
  real,dimension(ilg,icc) :: nconc_rzw_nh4          !< ammonium concentration in rooting zone for individual PFTs (\f$ g N/g water \f$)
  real,dimension(ilg,icc) :: nconc_rzw_no3          !< nitrate concentration in rooting zone for individual PFTs (\f$ g N/g water \f$)
  real,dimension(ilg,iccp1) :: nh4_mass_in          !< incoming ammonium (NH4+) pool before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,iccp1) :: no3_mass_in          !< incoming nitrate (NO3-) pool before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,icc) :: finerootfr             !< fraction of fine roots for individual PFTs
  real,dimension(ilg,icc) :: ndemandveg_l           !< leaf nitrogen demand for individual PFTs (\f$g N/m^2 day\f$)
  real,dimension(ilg,icc) :: ndemandveg_s           !< stem nitrogen demand for individual PFTs (\f$g N/m^2 day\f$)
  real,dimension(ilg,icc) :: ndemandveg_r           !< root nitrogen demand for individual PFTs (\f$g N/m^2 day\f$)
  real,dimension(ilg,icc) :: nuptakeveg_a_ptnl_nh4  !< potential active nh4+ uptake for individual PFTs (\f$g N/m^2 day\f$)
  real,dimension(ilg) :: nuptake_a_ptnl_nh4         !< grid avg. potential active nh4+ uptake (\f$g N/m^2 day\f$)
  real,dimension(ilg,icc) :: nuptakeveg_a_ptnl_no3  !< potential active no3- uptake for individual PFTs (\f$g N/m^2 day\f$)
  real,dimension(ilg) :: nuptake_a_ptnl_no3         !< grid avg. potential active no3- uptake (\f$g N/m^2 day\f$)
  real,dimension(ilg,icc) :: ndeffrac_wp            !< N deficit fraction used to calculate nuptake_a_coeff
  !
  temp = 0.0
  temp_s = 0.0
  temp_r = 0.0
  temp_nh4 = 0.0
  temp_no3 = 0.0
  temp_mineral = 0.0
  diff = 0.0
  total_nuptake_p = 0.0
  total_nuptake_a_ptnl = 0.0

  do i = il1,il2
    nuptake_a_ptnl_nh4(i) = 0.0
    nuptake_a_ptnl_no3(i) = 0.0
    do j = 1,icc
       ndemandveg_l(i,j) = 0.0
       ndemandveg_s(i,j) = 0.0
       ndemandveg_r(i,j) = 0.0
       ndemandveg_l_npp(i,j) = 0.0
       ndemandveg_s_npp(i,j) = 0.0
       ndemandveg_r_npp(i,j) = 0.0
       ndemandveg_wp(i,j) = 0.0
       ndemandveg_wp_npp(i,j) = 0.0
       nconc_rzw_nh4(i,j) = 0.0
       nconc_rzw_no3(i,j) = 0.0
       rootzw(i,j) = 0.0
       qfc_rz(i,j) = 0.0
       nuptakeveg_p_nh4(i,j) = 0.0
       nuptakeveg_p_no3(i,j) = 0.0
       nuptakeveg_a_ptnl_nh4(i,j) = 0.0
       nuptakeveg_a_ptnl_no3(i,j) = 0.0
       nuptakeveg_a_actl_nh4(i,j) = 0.0
       nuptakeveg_a_actl_no3(i,j) = 0.0
       nuptakeveg_nh4(i,j) = 0.0
       nuptakeveg_no3(i,j) = 0.0
       finerootfr(i,j) = 0.0
       ndeffrac_wp(i,j) = 0.0
    end do ! loop 110
    do j = 1,iccp1
      no3_mass_in(i,j) = 0.0
      nh4_mass_in(i,j) = 0.0
    end do ! loop 120
  end do ! loop 100

  !> Nitrogen demand for individual PFTs based on current time step's NPP
  !! (which we call net change). We realized that the NPP-based ndemand
  !! won't work during periods of negative NPP
  do j = 1,icc
     pftkind = ctempfts(j)
     do i = il1,il2

        if (fcancmx(i,j) > 0.0) then

           if (ntchlveg(i,j) > 0.0) then
              ! comment out this and the following positive-netchange-if-conditions
              ! (for L, S, and R) if you wanna compare annual values of the two
              ! demands (npp-based & pool-based)
              ndemandveg_l_npp(i,j) = ntchlveg(i,j) * (deltat / 963.62) * 1000. &
                                      / c2n_lmin(sort(j)) ! in (g N/m^2 day)
           end if

           if (ntchsveg(i,j) > 0.0) then
              select case (pftkind)
              case ('NdlEvgTr','NdlDcdTr','BdlEvgTr','BdlDCoTr','BdlDDrTr','CropC3  ','CropC4  ')
                 ndemandveg_s_npp(i,j) = ntchsveg(i,j) * (deltat / 963.62) * 1000. &
                                       / c2n_smin(sort(j)) ! in (g N/m^2 day)
              case ('GrassC3 ','GrassC4 ')
                 ! do nothing
              case default
                 print * ,'Unknown CTEM PFT in nuptake ',pftkind
                 call errorHandler('nuptake', - 1)
              end select
           end if

           if (ntchrveg(i,j) > 0.0) then
              ndemandveg_r_npp(i,j) = ntchrveg(i,j) * (deltat / 963.62) * 1000. &
                                      / c2n_rmin(sort(j)) ! in (g N/m^2 day)
           end if

           ndemandveg_wp_npp(i,j) = ndemandveg_l_npp(i,j) + ndemandveg_s_npp(i,j) &
                                    + ndemandveg_r_npp(i,j) ! in (g N/m^2 day)
      end if ! fcancmx
     end do ! loop 140
  end do ! loop 130

  !> Nitrogen demand for individual PFTs based on whole plant's carbon pools
  !! and minimum C:N ratios

  do j = 1,icc
     pftkind = ctempfts(j)
     do i = il1,il2

       if (fcancmx(i,j) > 0.0) then

         if (gleafmas(i,j) > 0.0 .and. lfstatus(i,j) /= 3 .and. lfstatus(i,j) /= 4) then
            ! NO demand for leaves in fall and dormant phenology modes
            ndemandveg_l(i,j) = gleafmas(i,j) * 1000. / c2n_lmin(sort(j))   ! in (g N/m^2)
            ndemandveg_l(i,j) = max(0.0, ndemandveg_l(i,j) - ngleafmas(i,j))
         end if

         if (stemmass(i,j) > 0.0 .and. ntchsveg(i,j) > 0.0 ) then
            ndemandveg_s(i,j) = stemmass(i,j) * 1000. / c2n_smin(sort(j))   ! in (g N/m^2)
            ndemandveg_s(i,j) = max(0.0, ndemandveg_s(i,j) - nstemmass(i,j))
         end if

         if (rootmass(i,j) > 0.0 .and. ntchrveg(i,j) > 0.0 ) then
            ndemandveg_r(i,j) = rootmass(i,j) * 1000. / c2n_rmin(sort(j))   ! in (g N/m^2)
            ndemandveg_r(i,j) = max(0.0, ndemandveg_r(i,j) - nrootmass(i,j))
         end if

         ndemandveg_wp(i,j) = ndemandveg_l(i,j) + ndemandveg_s(i,j) &
                              + ndemandveg_r(i,j) ! in (g N/m^2)

       end if !fcancmx
     end do ! loop 160
  end do ! loop 150

  !> Water content of the rooting zone (mm or kg/m2) and total water removed from
  !! soil layers above the rooting zone by transpiration (g/m2.day)
  do j = 1,icc
    do i = il1,il2
      do k = 1, ignd

         if (zbotw(i,k) <= rootdpth(i,j)) then
            !! water in rooting zone (mm or kg/m2).
            !! qfc unit is kg/m2.sec = mm/s (average daily transpiration)
            rootzw(i,j) = rootzw(i,j) + 1000. * thliq(i,k) * delzw(i,k)
            !! total water removed (g/m2.day or 10^(-3) mm/day)
            qfc_rz(i,j) = qfc_rz(i,j) + 1000. * 86400. * qfc(i,k)
         end if

      end do ! loop 190
      rootzw(i,j) = rootzw(i,j) * 1000. ! convert to (g/m2)

      !! NH4+ & NO3- concentrations in rooting zone water (g.N/g.water)
      if (rootzw(i,j) /= 0.0) then
        nconc_rzw_nh4(i,j) = nh4_mass(i,j) / rootzw(i,j)
        nconc_rzw_no3(i,j) = no3_mass(i,j) / rootzw(i,j)
      end if

    end do ! loop 180
  end do ! loop 170

  !> Passive nitrogen uptake

  do j = 1,icc
     do i = il1,il2

        if (fcancmx(i,j) > 0.0) then

           !! we need two coeffs to control how much of the NH4/NO3 is accessible
           nuptakeveg_p_nh4(i,j) = 1.0 * qfc_rz(i,j) * coeff_p_nh4 &
                                   * nconc_rzw_nh4(i,j) ! in (g N/m2 day)
           nuptakeveg_p_no3(i,j) = 1.0 * qfc_rz(i,j) * coeff_p_no3 &
                                   * nconc_rzw_no3(i,j) ! in (g N/m2 day)

          if (nuptakeveg_p_nh4(i,j) < 0.0) then
             write(*,*)'Negative passive NH4+ uptake'
             write(*,*)'nuptakeveg_p_nh4 lt zero at i=',i,' for pft=',j
             write(*,*)'nuptakeveg_p_nh4 = ',nuptakeveg_p_nh4(i,j)
             call errorHandler('nuptake', - 2)
          end if

          if (nuptakeveg_p_no3(i,j) < 0.0) then
             write(*,*)'Negative passive NO3- uptake'
             write(*,*)'nuptakeveg_p_no3 lt zero at i=',i,' for pft=',j
             write(*,*)'nuptakeveg_p_no3 = ',nuptakeveg_p_no3(i,j)
             call errorHandler('nuptake', - 3)
          end if

        end if !fcancmx
     end do ! loop 210
  end do ! loop 200

  !> Fraction of fine roots based on total root biomass
  do j = 1,ican
     do m = reindexPFTs(j,1),reindexPFTs(j,2)
        do i = il1,il2
           select case (classpfts(j))

           case ('NdlTr','BdlTr','Crops')
               finerootfr(i,m) = 1.0 - rootmass(i,m) / (0.6 + rootmass(i,m))
           case ('Grass')  ! grasses
               finerootfr(i,m) = 1.0
           case default
              print * ,'Unknown CLASS PFT in nuptake ',classpfts(j)
              call errorHandler('nuptake', - 4)
           end select
        end do ! loop 240
     end do ! loop 230
  end do ! loop 220

  !> Potential (i.e., max. possible) active nitrogen uptake
  !! Note: potential "total" nitrogen uptake = passive uptake + potential active uptake
  do j = 1,icc
     do i = il1,il2

       if (fcancmx(i,j) > 0.0) then

          temp = coeff_a * (finerootfr(i,j) * rootmass(i,j) * 1000.) ! rootmass converted to g.C/m2
          temp_mineral = kphalf * rootdpth(i,j) + (nh4_mass(i,j)/b_nh4) &
                         + (no3_mass(i,j)/b_no3)

          if (rootdpth(i,j) /= 0.0 .and. temp_mineral /= 0.0) then
             nuptakeveg_a_ptnl_nh4(i,j) = 1.0 * (nh4_mass(i,j)/b_nh4) &
                                          * temp / temp_mineral ! in (g N/m2 day)
             nuptakeveg_a_ptnl_no3(i,j) = 1.0 * (no3_mass(i,j)/b_no3) &
                                          * temp / temp_mineral ! in (g N/m2 day)
          end if
          temp = 0.0
          temp_mineral = 0.0

          ! grid avg. (g N/m2 day)
          nuptake_a_ptnl_nh4(i) = nuptake_a_ptnl_nh4(i) + nuptakeveg_a_ptnl_nh4(i,j) &
                                                          * fcancmx(i,j)
          nuptake_a_ptnl_no3(i) = nuptake_a_ptnl_no3(i) + nuptakeveg_a_ptnl_no3(i,j) &
                                                          * fcancmx(i,j)

          if (nuptakeveg_a_ptnl_nh4(i,j) < 0.0) then
             write(*,*)'nuptakeveg_a_ptnl_nh4 lt zero at i=',i,' for pft=',j
             write(*,*)'nuptakeveg_a_ptnl_nh4 = ',nuptakeveg_a_ptnl_nh4(i,j)
             call errorHandler('nuptake', - 5)
          end if
          if (nuptakeveg_a_ptnl_no3(i,j) < 0.0) then
             write(*,*)'nuptakeveg_a_ptnl_no3 lt zero at i=',i,' for pft=',j
             write(*,*)'nuptakeveg_a_ptnl_no3 = ',nuptakeveg_a_ptnl_no3(i,j)
             call errorHandler('nuptake', - 6)
          end if

       end if !fcancmx
     end do ! loop 260
  end do ! loop 250

  !> Actual active nitrogen uptake
  do j = 1,icc
     do i = il1,il2

        if (fcancmx(i,j) > 0.0) then

           total_nuptake_p = nuptakeveg_p_nh4(i,j) + nuptakeveg_p_no3(i,j)
           total_nuptake_a_ptnl = nuptakeveg_a_ptnl_nh4(i,j) + nuptakeveg_a_ptnl_no3(i,j)

           ! replace ndemandveg_wp_npp with ndemandveg_wp in this do loop if
           ! you wanna use the pool-based ndemand instead of the npp-based one
          if (ndemandveg_wp_npp(i,j) >= (total_nuptake_p+total_nuptake_a_ptnl)) then

              nuptakeveg_a_actl_nh4(i,j) = nuptakeveg_a_ptnl_nh4(i,j)
              nuptakeveg_a_actl_no3(i,j) = nuptakeveg_a_ptnl_no3(i,j)

          else if ((ndemandveg_wp_npp(i,j) >= total_nuptake_p) .and. &
                  (ndemandveg_wp_npp(i,j) < (total_nuptake_p+total_nuptake_a_ptnl))) then

              nuptakeveg_a_actl_nh4(i,j) = (ndemandveg_wp_npp(i,j) - total_nuptake_p) &
                                    * (nuptakeveg_a_ptnl_nh4(i,j) / total_nuptake_a_ptnl)
              nuptakeveg_a_actl_no3(i,j) = (ndemandveg_wp_npp(i,j) - total_nuptake_p) &
                                    * (nuptakeveg_a_ptnl_no3(i,j) / total_nuptake_a_ptnl)

          else if (ndemandveg_wp_npp(i,j) < total_nuptake_p) then

              nuptakeveg_a_actl_nh4(i,j) = 0.0
              nuptakeveg_a_actl_no3(i,j) = 0.0

          end if
          !
          nuptakeveg_nh4(i,j) = nuptakeveg_p_nh4(i,j) + nuptakeveg_a_actl_nh4(i,j) !in (g N/m2 day)
          nuptakeveg_no3(i,j) = nuptakeveg_p_no3(i,j) + nuptakeveg_a_actl_no3(i,j) !in (g N/m2 day)

        end if !fcancmx
     end do ! loop 280
  end do ! loop 270

  !> Updating pools and checking the mass conservation
  !!
  !! Note that for the nrootmass(i,j) pool, the total nuptake (nuptakeveg_nh4(i,j)+nuptakeveg_no3(i,j))
  !! comes in through nallocveg_l/s/r(i,j) in nallocate.f90, therefore no need to update the
  !! nrootmass(i,j) pool here.
  do j = 1,icc
     do i = il1,il2

       !! nh4_mass & no3_mass
        no3_mass_in(i,j) = no3_mass(i,j) !to check the balance
        nh4_mass_in(i,j) = nh4_mass(i,j) !to check the balance

        nh4_mass(i,j) = nh4_mass(i,j) - real(spinfast) * nuptakeveg_nh4(i,j)
        no3_mass(i,j) = no3_mass(i,j) - real(spinfast) * nuptakeveg_no3(i,j)

        !! Adjusting outfluxes to prevent negative nh4_mass(i,j)
        if (nh4_mass(i,j) < 0.0) then
            write(*,*)'nh4_mass lt zero in nuptake.f90 at i=',i,' for pft=',j
            ! write(*,*)'nh4_mass_in(i,j) = ',nh4_mass_in(i,j)
            ! write(*,*)'nh4_mass(i,j) = ',nh4_mass(i,j)
            ! write(*,*)'nuptakeveg_nh4(i,j) = ',real(spinfast) * nuptakeveg_nh4(i,j)
            write(*,*)'adjusting outfluxes to prevent negative nh4_mass(i,j)'
            temp = real(spinfast) * nuptakeveg_nh4(i,j)
            nuptakeveg_nh4(i,j) = nuptakeveg_nh4(i,j) - nuptakeveg_nh4(i,j) &
                                                  * abs(nh4_mass(i,j)/temp)
            nh4_mass(i,j) = 0.0
            temp = 0.0
        end if

        !! Adjusting outfluxes to prevent negative no3_mass(i,j)
        if (no3_mass(i,j) < 0.0) then
            write(*,*)'no3_mass lt in nuptake.f90 zero at i=',i,' for pft=',j
            ! write(*,*)'no3_mass(i,j) = ',no3_mass(i,j)
            ! write(*,*)'nuptakeveg_no3(i,j) = ',nuptakeveg_no3(i,j)
            write(*,*)'adjusting outfluxes to prevent negative no3_mass(i,j)'
            temp = real(spinfast) * nuptakeveg_no3(i,j)
            nuptakeveg_no3(i,j) = nuptakeveg_no3(i,j) - nuptakeveg_no3(i,j) &
                                                  * abs(no3_mass(i,j)/temp)
            no3_mass(i,j) = 0.0
            temp = 0.0
        end if

        !! Checking mass conservation for nh4_mass(i,j)
        if ((nh4_mass_in(i,j) - nh4_mass(i,j) - nuptakeveg_nh4(i,j)) > ntolerance &
                                                        .and. spinfast == 1) then
            write(*,*)'imbalance in ammonium pool at (i)=',i,'pft=',j
            call errorHandler('nuptake', - 7)
        end if

        !checking mass conservation for no3_mass(i,j)
        if ((no3_mass_in(i,j) - no3_mass(i,j) - nuptakeveg_no3(i,j)) > ntolerance &
                                                        .and. spinfast == 1) then
            write(*,*)'imbalance in nitrate pool at (i)=',i,'pft=',j
            call errorHandler('nuptake', - 8)
        end if

     end do ! loop 300
  end do ! loop 290

  return
end subroutine nuptake
