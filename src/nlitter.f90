!> \file
!! Calculates the N litter generated from leaves, stem, and root components after
!! vegetation dies due to reduced growth efficiency or due to aging (the intrinsic mortality)
!> @author A. Asaadi
!!

subroutine nlitter(il1, il2, sort, fcancmx, spinfast, lfstatus, iday, & !In
                   tltrleaf, tltrstem, tltrroot, gl2bl_grass_cflux, & !In
                   bl2ltr_grass_cflux, gleafmas, bleafmas, stemmass, & !In
                   rootmass, c2nveg_l, & !In
                   ngleafmas, ngleafmas_ns, ngleafmas_s, nbleafmas, & !In/Out
                   nstemmass, nstemmass_ns, nstemmass_s, nrootmass, & !In/Out
                   nrootmass_ns, nrootmass_s, nlitrmass, & ! In/Out
                   gl2bl_grass_nflux, nlitrveg_l, nlitrveg_s, nlitrveg_r) !Out

  use classicParams, only : ilg, ignd, icc, iccp1, ctempfts, nresorp_coeff, &
                            ntolerance, c2n_lmin, deltat

  implicit none

  integer,intent(in) :: il1      !< il1=1
  integer,intent(in) :: il2      !< il2=ilg (no. of grid cells in latitude circle)
  integer :: iday                !< day of year
  integer,intent(in) :: spinfast !< spinup factor for soil carbon & nitrogen pools
  integer,intent(in),dimension(ilg,icc) :: lfstatus  !< integer indicating leaf status or mode (max. growth=1, normal growth=2, fall=3, no leaves=4)
  integer,intent(in),dimension(icc) :: sort          !< index for correspondence between 9 pfts and the 12 values in parameters vectors
  real,dimension(ilg) :: afrleaf_redu_sh  !< coeff. for reducing afrleaf after summer solstice in southern hemisphere
  real,intent(in),dimension(ilg,icc)  :: fcancmx            !< max. fractional coverage of ctem's 9 pfts
  real,intent(in),dimension(ilg,icc)  :: tltrleaf           !< total carbon leaf litter fall rate (u-mol co2/m2.sec)
  real,intent(in),dimension(ilg,icc)  :: tltrstem           !< total carbon stem litter fall rate (u-mol co2/m2.sec)
  real,intent(in),dimension(ilg,icc)  :: tltrroot           !< total carbon root litter fall rate (u-mol co2/m2.sec)
  real,intent(in),dimension(ilg,icc)  :: gleafmas           !< green leaf carbon mass for individual PFTs (\f$kg C/m^2\f$)
  real,intent(in),dimension(ilg,icc)  :: bleafmas           !< brown leaf carbon mass for individual PFTs (\f$kg c/m^2\f$)
  real,intent(in),dimension(ilg,icc)  :: stemmass           !< stem carbon mass for individual PFTs (\f$kg C/m^2\f$)
  real,intent(in),dimension(ilg,icc)  :: rootmass           !< root carbon mass for individual PFTs (\f$kg C/m^2\f$)
  real,intent(in),dimension(ilg,icc)  :: gl2bl_grass_cflux  !< carbon flux from gleafmas to bleafmass (\f$kg C/m^2 day\f$)
  real,intent(in),dimension(ilg,icc)  :: bl2ltr_grass_cflux !< litter carbon flux from bleafmas to litrmass (\f$kg C/m^2 day\f$)
  real,intent(in),dimension(ilg,icc)  :: c2nveg_l           !< simulated daily C:N ratio for leaves

  real,intent(out),dimension(ilg,icc) :: nlitrveg_l         !< leaf N litterfall (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nlitrveg_s         !< stem N litterfall (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nlitrveg_r         !< root N litterfall (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: gl2bl_grass_nflux  !< N flux from ngleafmas to nbleafmas (\f$g N/m^2 day\f$)

  real,intent(inout),dimension(ilg,icc) :: ngleafmas        !< green leaf nitrogen mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: ngleafmas_ns     !< non-structural green leaf N mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: ngleafmas_s      !< structural green leaf N mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: nbleafmas        !< brown leaf nitrogen mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: nstemmass        !< stem nitrogen mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: nstemmass_ns     !< non-structural stem N mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: nstemmass_s      !< structural stem N mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: nrootmass        !< root nitrogen mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: nrootmass_ns     !< non-structural root N mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: nrootmass_s      !< structural root N mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,iccp1) :: nlitrmass      !< N litter mass for individual PFTs + bare (\f$g N/m^2\f$)

  ! local variables
  integer :: i, j
  character(8) :: pftkind
  real :: temp, temp1, temp2, temp3  !< temporary variable
  real :: gleafltr_fr  !< fraction of C gleafmas falling as litter
  real :: stemltr_fr   !< fraction of C stemmass falling as litter
  real :: rootltr_fr   !< fraction of C rootmass falling as litter
  real,dimension(ilg,icc) :: ngleafmas_ns_in  !< incoming non-structural N green leaf mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,icc) :: ngleafmas_s_in   !< incoming structural N green leaf mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,icc) :: ngleafmas_in     !< incoming total N green leaf mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,icc) :: nbleafmas_in     !< incoming N brown leaf mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,icc) :: nstemmass_ns_in  !< incoming non-structural N stem mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,icc) :: nstemmass_s_in   !< incoming structural N stem mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,icc) :: nstemmass_in     !< incoming total N stem mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,icc) :: nrootmass_ns_in  !< incoming non-structural N root mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,icc) :: nrootmass_s_in   !< incoming structural N root mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,icc) :: nrootmass_in     !< incoming total N root mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,iccp1) :: nlitrmass_in   !< incoming N litter mass before being updated (\f$g N/m^2\f$)

  !
  temp = 0.0
  temp1 = 0.0
  temp2 = 0.0
  temp3 = 0.0
  gleafltr_fr = 0.0
  stemltr_fr  = 0.0
  rootltr_fr  = 0.0
  !
  do i = il1,il2
     do j = 1,icc
        nlitrveg_l(i,j) = 0.0
        nlitrveg_s(i,j) = 0.0
        nlitrveg_r(i,j) = 0.0
        ngleafmas_ns_in(i,j) = 0.0
        ngleafmas_s_in(i,j) = 0.0
        ngleafmas_in(i,j) = 0.0
        nbleafmas_in(i,j) = 0.0
        nstemmass_ns_in(i,j) = 0.0
        nstemmass_s_in(i,j) = 0.0
        nstemmass_in(i,j) = 0.0
        nrootmass_ns_in(i,j) = 0.0
        nrootmass_s_in(i,j) = 0.0
        nrootmass_in(i,j) = 0.0
        nlitrmass_in(i,j) = 0.0
        gl2bl_grass_nflux(i,j) = 0.0
     end do ! loop 110
        nlitrmass_in(i,iccp1) = 0.0
  end do ! loop 100

  !> Litterfall is calculated based on the fraction of L, S, and R carbon mass falling as
  !! litter multiplied by their N mass counterparts.
  do j = 1,icc
     pftkind = ctempfts(j)
     do i = il1,il2

       if (fcancmx(i,j) > 0.0) then

          !! Leaf N mass falling as litter    
          select case (pftkind)
          case ('GrassC3 ','GrassC4 ')

             if (ngleafmas(i,j) > 0.0 .and. gleafmas(i,j) /= 0.0) gl2bl_grass_nflux(i,j) = &
                       (gl2bl_grass_cflux(i,j) / (gl2bl_grass_cflux(i,j) + gleafmas(i,j))) &
                       * ngleafmas(i,j)
             if (bleafmas(i,j) /= 0.0)  nlitrveg_l(i,j) = &
                                  (bl2ltr_grass_cflux(i,j) / bleafmas(i,j)) * nbleafmas(i,j)           

          case ('NdlEvgTr','NdlDcdTr','BdlEvgTr','BdlDCoTr','BdlDDrTr','CropC3  ','CropC4  ') ! trees and crops   
   
             if (gleafmas(i,j) /= 0.0) then
                temp1 = (deltat/963.62) * tltrleaf(i,j) ! tltrleaf converted to (kg C/m^2 .day)
                gleafltr_fr = min(temp1 / (temp1 + gleafmas(i,j)), 1.0)
             end if

             !> leaf N resorption during fall season for dcd trees (calculated in
             !! nallocate.f90 subroutine) has been set to 54% thus the remaining
             !! 46% goes to the leaf litter for these pfts.

             !! resorption of N for BdlDCoTr, BdlDDrTr, NdlDcTr PFTs during leaf fall
             if (lfstatus(i,j) == 3  .and. (pftkind == 'BdlDCoTr' .or. pftkind == 'BdlDDrTr' &
                                                             .or. pftkind == 'NdlDcTr ')) then
                nlitrveg_l(i,j) = (1.0 - nresorp_coeff(sort(j))) * gleafltr_fr &
                                  * ngleafmas(i,j) ! in (g N/m^2 day)

             else ! crops, evg, and not fall season for dcd
                nlitrveg_l(i,j) = gleafltr_fr * ngleafmas(i,j)
             end if
             gleafltr_fr = 0.0

          case default
             print * ,'Unknown CTEM PFT in nlitter ',pftkind
             call errorHandler('nlitter', - 1)
          end select
   
          !! Stem N mass falling as litter
          if (stemmass(i,j) /= 0.0) then
             temp2 = (deltat/963.62) * tltrstem(i,j)
             stemltr_fr = min(temp2 / (temp2 + stemmass(i,j)), 1.0)
          end if
          nlitrveg_s(i,j) = stemltr_fr * nstemmass(i,j)
          temp2 = 0.0
          stemltr_fr = 0.0

          !! Root N mass falling as litter
          if (rootmass(i,j).ne.0.0) then
             temp3 = (deltat/963.62) * tltrroot(i,j)
             rootltr_fr = min(temp3 / (temp3 + rootmass(i,j)), 1.0)
          end if
          nlitrveg_r(i,j) = rootltr_fr * nrootmass(i,j)
          temp3 = 0.0
          rootltr_fr = 0.0

      end if !for fcancmx
     end do ! loop 130
  end do ! loop 120

  !> Updating pools and checking the mass conservation
  do j= 1,icc
     pftkind = ctempfts(j)
     do i = il1,il2
      
        ngleafmas_ns_in(i,j) = ngleafmas_ns(i,j)
        ngleafmas_s_in(i,j) = ngleafmas_s(i,j)
        ngleafmas_in(i,j) = ngleafmas(i,j)
        nbleafmas_in(i,j) = nbleafmas(i,j)
        nstemmass_ns_in(i,j) = nstemmass_ns(i,j)
        nstemmass_s_in(i,j) = nstemmass_s(i,j)
        nstemmass_in(i,j) = nstemmass(i,j)
        nrootmass_ns_in(i,j) = nrootmass_ns(i,j)
        nrootmass_s_in(i,j) = nrootmass_s(i,j)
        nrootmass_in(i,j) = nrootmass(i,j)
        nlitrmass_in(i,j) = nlitrmass(i,j)

        !! 1) ngleafmas

        if (ngleafmas_in(i,j) /= 0.0) then

           select case (pftkind)

           case ('GrassC3 ','GrassC4 ')
              ngleafmas_ns(i,j) = ngleafmas_ns_in(i,j) - gl2bl_grass_nflux(i,j) &
                                  * (ngleafmas_ns_in(i,j) / ngleafmas_in(i,j))
              ngleafmas_s(i,j) = ngleafmas_s_in(i,j) - gl2bl_grass_nflux(i,j) &
                                 * (ngleafmas_s_in(i,j) / ngleafmas_in(i,j))

           case ('NdlEvgTr','NdlDcdTr','BdlEvgTr','BdlDCoTr','BdlDDrTr','CropC3  ','CropC4  ')
              ngleafmas_ns(i,j) = ngleafmas_ns_in(i,j) - nlitrveg_l(i,j) &
                                  * (ngleafmas_ns_in(i,j) / ngleafmas_in(i,j))
              ngleafmas_s(i,j) = ngleafmas_s_in(i,j) - nlitrveg_l(i,j) &
                                 *(ngleafmas_s_in(i,j) / ngleafmas_in(i,j))
            
           case default
              print * ,'Unknown CTEM PFT in nlitter ',pftkind
              call errorHandler('nlitter', - 2)
           end select

        end if !for ngleafmas

        ngleafmas(i,j) = ngleafmas_ns(i,j) + ngleafmas_s(i,j)

        !! Adjusting outfluxes to prevent negative ngleafmas_ns(i,j)
        if (ngleafmas_ns(i,j) < 0.0) then
           write(*,*)'ngleafmas_ns lt zero at i=',i,' for pft=',j
           ! write(*,*)'ngleafmas_ns(i,j)     = ',ngleafmas_ns(i,j)
           ! write(*,*)'nlitrveg_l(i,j)       = ',nlitrveg_l(i,j)
           ! write(*,*)'gl2bl_grass_nflux(i,j)= ',gl2bl_grass_nflux(i,j)
           write(*,*)'adjusting outfluxes to prevent negative ngleafmas_ns(i,j)'

           select case (pftkind)

           case ('GrassC3 ','GrassC4 ')
              temp = gl2bl_grass_nflux(i,j) * (ngleafmas_ns_in(i,j) / ngleafmas_in(i,j))
              gl2bl_grass_nflux(i,j) = gl2bl_grass_nflux(i,j) - gl2bl_grass_nflux(i,j) &
                                       * abs(ngleafmas_ns(i,j) / temp)
              ngleafmas_s(i,j) = ngleafmas_s_in(i,j) - gl2bl_grass_nflux(i,j) &
                                 * (ngleafmas_s_in(i,j) / ngleafmas_in(i,j))
            
           case ('NdlEvgTr','NdlDcdTr','BdlEvgTr','BdlDCoTr','BdlDDrTr','CropC3  ','CropC4  ')
              temp = nlitrveg_l(i,j) * (ngleafmas_ns_in(i,j) / ngleafmas_in(i,j))
              nlitrveg_l(i,j) = nlitrveg_l(i,j) - nlitrveg_l(i,j) &
                                * abs(ngleafmas_ns(i,j) / temp)
              ngleafmas_s(i,j) = ngleafmas_s_in(i,j) - nlitrveg_l(i,j) &
                                 * (ngleafmas_s_in(i,j) / ngleafmas_in(i,j))
            
           case default
              print * ,'Unknown CTEM PFT in nlitter ',pftkind
              call errorHandler('nlitter', - 3)
           end select
         
           ngleafmas_ns(i,j) = 0.0
           temp = 0.0
           ngleafmas(i,j) = ngleafmas_ns(i,j) + ngleafmas_s(i,j)
         
        end if ! for ngleafmas_ns

        !! Adjusting outfluxes to prevent negative ngleafmas_s(i,j)
        if (ngleafmas_s(i,j) < 0.0) then
           write(*,*)'ngleafmas_s lt zero at i=',i,' for pft=',j
           ! write(*,*)'ngleafmas_s(i,j)      = ',ngleafmas_s(i,j)
           ! write(*,*)'nlitrveg_l(i,j)       = ',nlitrveg_l(i,j)
           ! write(*,*)'gl2bl_grass_nflux(i,j)= ',gl2bl_grass_nflux(i,j)
           write(*,*)'adjusting outfluxes to prevent negative ngleafmas_s(i,j)'
         
           select case (pftkind)

           case ('GrassC3 ','GrassC4 ')
              temp = gl2bl_grass_nflux(i,j) * (ngleafmas_s_in(i,j) / ngleafmas_in(i,j))
              gl2bl_grass_nflux(i,j) = gl2bl_grass_nflux(i,j) - gl2bl_grass_nflux(i,j) &
                                       * abs(ngleafmas_s(i,j) / temp)
              ngleafmas_ns(i,j) = ngleafmas_ns_in(i,j) - gl2bl_grass_nflux(i,j) &
                                  *(ngleafmas_ns_in(i,j) / ngleafmas_in(i,j))
            
           case ('NdlEvgTr','NdlDcdTr','BdlEvgTr','BdlDCoTr','BdlDDrTr','CropC3  ','CropC4  ')
              temp = nlitrveg_l(i,j) * (ngleafmas_s_in(i,j) / ngleafmas_in(i,j))
              nlitrveg_l(i,j) = nlitrveg_l(i,j) - nlitrveg_l(i,j) &
                                * abs(ngleafmas_s(i,j) / temp)
              ngleafmas_ns(i,j) = ngleafmas_ns_in(i,j) - nlitrveg_l(i,j) &
                                  * (ngleafmas_ns_in(i,j) / ngleafmas_in(i,j))
           case default
              print * ,'Unknown CTEM PFT in nlitter ',pftkind
              call errorHandler('nlitter', - 4)
           end select
         
           ngleafmas_s(i,j) = 0.0
           temp = 0.0
           ngleafmas(i,j) = ngleafmas_ns(i,j) + ngleafmas_s(i,j)
         
        end if ! for ngleafmas_s

        !! Checking mass conservation for ngleafmas(i,j)

        select case (pftkind)

        case ('GrassC3 ','GrassC4 ')
           if ((ngleafmas_in(i,j) - ngleafmas(i,j) - gl2bl_grass_nflux(i,j)) > &
               ntolerance .and. spinfast == 1) then
               write(*,*)'imbalance in ngleafmas at (i)=',i,'pft=',j
               call errorHandler('nlitter', - 5)
           end if
         
        case ('NdlEvgTr','NdlDcdTr','BdlEvgTr','BdlDCoTr','BdlDDrTr','CropC3  ','CropC4  ')
           if ((ngleafmas_in(i,j) - ngleafmas(i,j) - nlitrveg_l(i,j)) > ntolerance &
                                                          .and. spinfast == 1) then
              write(*,*)'imbalance in ngleafmas at (i)=',i,'pft=',j
              call errorHandler('nlitter', - 6)
           end if

        case default
           print * ,'Unknown CTEM PFT in nlitter ',pftkind
           call errorHandler('nlitter', - 7)
        end select

        !! 2) nbleafmas

        select case (pftkind)

        case ('GrassC3 ','GrassC4 ')
           nbleafmas(i,j) = nbleafmas(i,j) + gl2bl_grass_nflux(i,j) - nlitrveg_l(i,j)
         
        case ('NdlEvgTr','NdlDcdTr','BdlEvgTr','BdlDCoTr','BdlDDrTr','CropC3  ','CropC4  ')
           nbleafmas(i,j) = 0.0
         
        case default
           print * ,'Unknown CTEM PFT in nlitter ',pftkind
           call errorHandler('nlitter', - 8)
        end select

        !! Adjusting outfluxes to prevent negative nbleafmas(i,j)
        if (nbleafmas(i,j) < 0.0) then
           write(*,*)'nbleafmas lt zero at i=',i,' for pft=',j
           ! write(*,*)'nbleafmas(i,j)        = ',nbleafmas(i,j)
           ! write(*,*)'nlitrveg_l(i,j)       = ',nlitrveg_l(i,j)
           ! write(*,*)'gl2bl_grass_nflux(i,j)= ',gl2bl_grass_nflux(i,j)
           write(*,*)'adjusting outfluxes to prevent negative nbleafmas(i,j)'

           select case (pftkind)

           case ('GrassC3 ','GrassC4 ')
              temp = nlitrveg_l(i,j)
              nlitrveg_l(i,j) = nlitrveg_l(i,j) - nlitrveg_l(i,j) &
                                * abs(nbleafmas(i,j) / temp)
            
           case ('NdlEvgTr','NdlDcdTr','BdlEvgTr','BdlDCoTr','BdlDDrTr','CropC3  ','CropC4  ')

              ! tress and crops, do nothing.
            
           case default
              print * ,'Unknown CTEM PFT in nlitter ',pftkind
              call errorHandler('nlitter', - 9)
           end select
         
           nbleafmas(i,j) = 0.0
           temp = 0.0
        end if

        !! Checking mass conservation for nbleafmas(i,j)
        if ((nbleafmas_in(i,j) - nbleafmas(i,j) + gl2bl_grass_nflux(i,j) &
             - nlitrveg_l(i,j)) > ntolerance .and. spinfast == 1) then
           write(*,*)'imbalance in nbleafmas at (i)=',i,'pft=',j
           call errorHandler('nlitter', - 10)
        end if

        !! 3) nstemmass

        if (nstemmass(i,j) /= 0.0) then
           nstemmass_ns(i,j) = nstemmass_ns_in(i,j) - nlitrveg_s(i,j) &
                               * (nstemmass_ns_in(i,j) / nstemmass_in(i,j))
           nstemmass_s(i,j) = nstemmass_s_in(i,j) - nlitrveg_s(i,j) &
                              * (nstemmass_s_in(i,j) / nstemmass_in(i,j))
        end if

        nstemmass(i,j) = nstemmass_ns(i,j) + nstemmass_s(i,j)

        !! Adjusting outfluxes to prevent negative nstemmass_ns(i,j)
        if (nstemmass_ns(i,j) < 0.0) then
           write(*,*)'nstemmass_ns lt zero at i=',i,' for pft=',j
           ! write(*,*)'nstemmass_ns(i,j)= ',nstemmass_ns(i,j)
           ! write(*,*)'nlitrveg_s(i,j)  = ',nlitrveg_s(i,j)
           write(*,*)'adjusting outfluxes to prevent negative nstemmass_ns(i,j)'

           temp = nlitrveg_s(i,j) * (nstemmass_ns_in(i,j) / nstemmass_in(i,j))
           nlitrveg_s(i,j) = nlitrveg_s(i,j) - nlitrveg_s(i,j) &
                             * abs(nstemmass_ns(i,j) / temp)
           nstemmass_ns(i,j) = 0.0
           temp = 0.0
           nstemmass_s(i,j) = nstemmass_s_in(i,j) - nlitrveg_s(i,j)  &
                              * (nstemmass_s_in(i,j) / nstemmass_in(i,j))
           nstemmass(i,j) = nstemmass_ns(i,j) + nstemmass_s(i,j)
        end if

        !! Adjusting outfluxes to prevent negative nstemmass_s(i,j)
        if (nstemmass_s(i,j) < 0.0) then
           write(*,*)'nstemmass_s lt zero at i=',i,' for pft=',j
           !write(*,*)'nstemmass_s(i,j) = ',nstemmass_s(i,j)
           !write(*,*)'nlitrveg_s(i,j)  = ',nlitrveg_s(i,j)
           write(*,*)'adjusting outfluxes to prevent negative nstemmass_s(i,j)'

           temp = nlitrveg_s(i,j) * (nstemmass_s_in(i,j) / nstemmass_in(i,j))
           nlitrveg_s(i,j) = nlitrveg_s(i,j) - nlitrveg_s(i,j) &
                             * abs(nstemmass_s(i,j) / temp)
           nstemmass_s(i,j) = 0.0
           temp = 0.0
           nstemmass_ns(i,j) = nstemmass_ns_in(i,j) - nlitrveg_s(i,j) &
                               * (nstemmass_ns_in(i,j) / nstemmass_in(i,j))
           nstemmass(i,j) = nstemmass_ns(i,j) + nstemmass_s(i,j)
        end if

        !! Checking mass conservation for nstemmass(i,j)
        if ((nstemmass_in(i,j) - nstemmass(i,j) - nlitrveg_s(i,j)) > ntolerance &
            .and. spinfast == 1) then
           write(*,*)'imbalance in nstemmass at (i)=',i,'pft=',j
           call errorHandler('nlitter', - 11)
        end if

        !! 4) nrootmass

        if (nrootmass(i,j) /= 0.0) then
           nrootmass_ns(i,j) = nrootmass_ns(i,j) - nlitrveg_r(i,j) &
                               * (nrootmass_ns(i,j) / nrootmass(i,j))
           nrootmass_s(i,j) = nrootmass_s(i,j) - nlitrveg_r(i,j) &
                              * (nrootmass_s(i,j) / nrootmass(i,j))
        end if

        nrootmass(i,j) = nrootmass_ns(i,j) + nrootmass_s(i,j)

        !! Adjusting outfluxes to prevent negative nrootmass_ns(i,j)
        if (nrootmass_ns(i,j) < 0.0) then
           write(*,*)'nrootmass_ns lt zero at i=',i,' for pft=',j
           ! write(*,*)'nrootmass_ns(i,j)= ',nrootmass_ns(i,j)
           ! write(*,*)'nlitrveg_r(i,j)  = ',nlitrveg_r(i,j)
           write(*,*)'adjusting outfluxes to prevent negative nrootmass_ns(i,j)'

           temp = nlitrveg_r(i,j)*(nrootmass_ns(i,j)/nrootmass(i,j))
           nlitrveg_r(i,j) = nlitrveg_r(i,j) - nlitrveg_r(i,j) &
                             * abs(nrootmass_ns(i,j)/temp)
           nrootmass_ns(i,j) = 0.0
           temp = 0.0
           nrootmass_s(i,j) = nrootmass_s(i,j) - nlitrveg_r(i,j) &
                              * (nrootmass_s(i,j) / nrootmass(i,j))
           nrootmass(i,j) = nrootmass_ns(i,j) + nrootmass_s(i,j)
        end if

        !! Adjusting outfluxes to prevent negative nrootmass_s(i,j)
        if (nrootmass_s(i,j) < 0.0) then
           write(*,*)'nrootmass_s lt zero at i=',i,' for pft=',j
           ! write(*,*)'nrootmass_s(i,j) = ',nrootmass_s(i,j)
           ! write(*,*)'nlitrveg_r(i,j)  = ',nlitrveg_r(i,j)
           write(*,*)'adjusting outfluxes to prevent negative nrootmass_s(i,j)'

           temp = nlitrveg_r(i,j) * (nrootmass_s(i,j) / nrootmass(i,j))
           nlitrveg_r(i,j) = nlitrveg_r(i,j) - nlitrveg_r(i,j) * abs(nrootmass_s(i,j)/temp)
           nrootmass_s(i,j) = 0.0
           temp = 0.0
           nrootmass_ns(i,j) = nrootmass_ns(i,j) - nlitrveg_r(i,j) &
                               * (nrootmass_ns(i,j) / nrootmass(i,j))
           nrootmass(i,j) = nrootmass_ns(i,j) + nrootmass_s(i,j)
        end if

        !! Checking mass conservation for nrootmass(i,j)
        if ((nrootmass_in(i,j) - nrootmass(i,j) - nlitrveg_r(i,j)) > ntolerance &
            .and. spinfast == 1) then
           write(*,*)'imbalance in nrootmass at (i)=',i,'pft=',j
           call errorHandler('nlitter', - 12)
        end if

        !! 5) nlitrmass

        nlitrmass(i,j) = nlitrmass(i,j) + nlitrveg_l(i,j) + nlitrveg_s(i,j) + nlitrveg_r(i,j)

        if (nlitrmass(i,j) < 0.0) then
           write(*,*)'nlitrmass lt zero at i=',i,' for pft=',j
           write(*,*)'nlitrmass(i,j)  = ',nlitrmass(i,j)
           write(*,*)'nlitrveg_l(i,j) = ',nlitrveg_l(i,j)
           write(*,*)'nlitrveg_s(i,j) = ',nlitrveg_s(i,j)
           write(*,*)'nlitrveg_r(i,j) = ',nlitrveg_r(i,j)
           call errorHandler('nlitter', - 13)
        end if

        !! Checking mass conservation for nlitrmass(i,j)
        if ((nlitrmass_in(i,j) - nlitrmass(i,j) + nlitrveg_l(i,j)    &
                                                + nlitrveg_s(i,j)    &
                                                + nlitrveg_r(i,j) )  &
                                                > ntolerance         &
                                                .and. spinfast == 1) then
           write(*,*)'imbalance in nlitrmass at (i)=',i,'pft=',j
           write(*,*)'nlitrmass_in(i,j) = ',nlitrmass_in(i,j)
           write(*,*)'nlitrmass(i,j)    = ',nlitrmass(i,j)
           write(*,*)'nlitrveg_l(i,j)   = ',nlitrveg_l(i,j)
           write(*,*)'nlitrveg_s(i,j)   = ',nlitrveg_s(i,j)
           write(*,*)'nlitrveg_r(i,j)   = ',nlitrveg_r(i,j)
           call errorHandler('nlitter', - 14)
        end if

     end do ! loop 150
  end do ! loop 140

  return
end subroutine nlitter
