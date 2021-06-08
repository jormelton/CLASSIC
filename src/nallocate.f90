!> \file
!! Performs allocation of nitrogen uptaken by plant into its different components.
!> @author A. Asaadi
!!


subroutine nallocate(il1, il2, fcancmx, spinfast, lfstatus, sort, ailcg, lfthrs, radj, & ! In
                     iday, dayl, dayl_max, ntchlveg, ntchsveg, ntchrveg, tltrleaf, & ! In
                     ndemandveg_l_npp, ndemandveg_s_npp, ndemandveg_r_npp, & ! In
                     ndemandveg_wp_npp, nuptakeveg_p_nh4, nuptakeveg_nh4, & ! In
                     nuptakeveg_p_no3, nuptakeveg_no3, gleafmas, gleafmas_ns, & ! In
                     re_alloc_sr2l, c2nveg_l, c2nveg_s, c2nveg_r, leafns2s, & ! In
                     stemns2s, rootns2s, & ! In
                     ngleafmas, ngleafmas_ns, ngleafmas_s, nstemmass, nstemmass_ns, & ! In/Out
                     nstemmass_s, nrootmass, nrootmass_ns, nrootmass_s, nleafns2sveg, & ! In/Out
                     nstemns2sveg, nrootns2sveg, & ! In/Out
                     nntchveg_l, nntchveg_s, nntchveg_r, nallocveg_l, nallocveg_s, & ! Out
                     nallocveg_r, nresorpedveg_s, nresorpedveg_r, nre_allocveg_s2l, & ! Out
                     nre_allocveg_r2l) ! Out


  use classicParams, only : ilg, ignd, icc, iccp1, ntolerance, ctempfts, &
                            deltat, nresorp_coeff, min_ns2t_l, min_ns2t_s, &
                            min_ns2t_r, zero, c2n_lmin, c2n_smin, c2n_rmin

  implicit none

  integer,intent(in) :: il1       !< il1=1
  integer,intent(in) :: il2       !< il2=ilg (no. of grid cells in latitude circle)
  integer,intent(in) :: iday      !< day of year
  integer,intent(in) :: spinfast  !< spinup factor for soil carbon & nitrogen pools
  integer,intent(in),dimension(ilg,icc) :: lfstatus          !< integer indicating leaf status or mode (max. growth=1, normal growth=2, fall=3, no leaves=4)
  integer,intent(in),dimension(icc) :: sort                  !< index for correspondence between 9 pfts and the 12 values in parameters vectors
  real,intent(in),dimension(ilg) :: radj                     !< latitude in radians
  real,intent(in),dimension(ilg) :: dayl_max                 !< maximum daylength for at each location
  real,intent(in),dimension(ilg) :: dayl                     !< daylength at each location
  real,intent(in),dimension(ilg,icc) :: fcancmx              !< max. fractional coverage of ctem's 9 pfts
  real,intent(in),dimension(ilg,icc) :: ndemandveg_l_npp     !< leaf nitrogen demand for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(in),dimension(ilg,icc) :: ndemandveg_s_npp     !< stem nitrogen demand for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(in),dimension(ilg,icc) :: ndemandveg_r_npp     !< root nitrogen demand for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(in),dimension(ilg,icc) :: ndemandveg_wp_npp    !< whole plant nitrogen demand for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(in),dimension(ilg,icc) :: nuptakeveg_p_nh4     !< passive nh4+ uptake for individual PFTs (\f$g N/m^2 day\f$
  real,intent(in),dimension(ilg,icc) :: nuptakeveg_nh4       !< total nh4+ uptake for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(in),dimension(ilg,icc) :: nuptakeveg_p_no3     !< passive no3- uptake for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(in),dimension(ilg,icc) :: nuptakeveg_no3       !< total no3- uptake for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(in),dimension(ilg,icc) :: gleafmas             !< green leaf carbon mass for individual PFTs (\f$kg C/m^2\f$)
  real,intent(in),dimension(ilg,icc) :: gleafmas_ns          !< non-structural green leaf carbon mass for individual PFTs (\f$kg C/m^2\f$)
  real,intent(in),dimension(ilg,icc) :: re_alloc_sr2l        !< reallocated non-structural C (i.e. NSC) from stem and root to leaves during leaf out
  real,intent(in),dimension(ilg,icc) :: ailcg                !< green lai for ctem's 9 pfts
  real,intent(in),dimension(ilg,icc) :: lfthrs               !< threshold lai to determine leaf status
  real,intent(in),dimension(ilg,icc) :: c2nveg_l             !< simulated daily C:N ratio for leaves
  real,intent(in),dimension(ilg,icc) :: c2nveg_s             !< simulated daily C:N ratio for stem
  real,intent(in),dimension(ilg,icc) :: c2nveg_r             !< simulated daily C:N ratio for roots
  real,intent(in),dimension(ilg,icc) :: leafns2s             !< carbon flux from non-structural to structural leaf pool (\f$kg C/m^2.day\f$)
  real,intent(in),dimension(ilg,icc) :: stemns2s             !< carbon flux from non-structural to structural stem pool (\f$kg C/m^2.day\f$)
  real,intent(in),dimension(ilg,icc) :: rootns2s             !< carbon flux from non-structural to structural root pool (\f$kg C/m^2.day\f$)
  real,intent(in),dimension(ilg,icc) :: ntchlveg             !< net change in gleaf biomass after auto. resp. & allocation (\f$kg C/m^2 day\f$)
  real,intent(in),dimension(ilg,icc) :: ntchsveg             !< net change in stem biomass after auto. resp. & allocation (\f$kg C/m^2 day\f$)
  real,intent(in),dimension(ilg,icc) :: ntchrveg             !< net change in root biomass after auto. resp. & allocation (\f$kg C/m^2 day\f$)
  real,intent(in),dimension(ilg,icc) :: tltrleaf             !< total carbon leaf litter fall rate (u-mol co2/m2.sec)

  real,intent(inout),dimension(ilg,icc) :: ngleafmas         !< green leaf N mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: ngleafmas_ns      !< non-structural green leaf N mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: ngleafmas_s       !< structural green leaf N mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: nstemmass         !< stem nitrogen mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: nstemmass_ns      !< non-structural stem N mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: nstemmass_s       !< structural stem N mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: nrootmass         !< root nitrogen mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: nrootmass_ns      !< non-structural root N mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: nrootmass_s       !< structural root N mass for individual PFTs (\f$g N/m^2\f$)
  real,intent(inout),dimension(ilg,icc) :: nleafns2sveg      !< N flux from non-structural to structural leaf pool (\f$g N/m^2 day\f$)
  real,intent(inout),dimension(ilg,icc) :: nstemns2sveg      !< N flux from non-structural to structural stem pool (\f$g N/m^2 day\f$)
  real,intent(inout),dimension(ilg,icc) :: nrootns2sveg      !< N flux from non-structural to structural root pool (\f$g N/m^2 day\f$)

  real,intent(out),dimension(ilg,icc) :: nallocveg_l         !< N allocation to leaves for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nallocveg_s         !< N allocation to stem for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nallocveg_r         !< N allocation to root for individual PFTs (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nresorpedveg_s      !< N resorped from leaves to be allocated to stem (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nresorpedveg_r      !< N resorped from leaves to be allocated to root (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nre_allocveg_s2l    !< N reallocated from S to L during leaf out period (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nre_allocveg_r2l    !< N reallocated from R to L during leaf out period (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nntchveg_l          !< N net change in ngleafmas after allocation, re_allocation & resorption (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nntchveg_s          !< N net change in nstemmass after allocation, re_allocation & resorption (\f$g N/m^2 day\f$)
  real,intent(out),dimension(ilg,icc) :: nntchveg_r          !< N net change in nrootmass after allocation, re_allocation & resorption (\f$g N/m^2 day\f$)

  ! local variables
  integer :: i, j
  character(8) :: pftkind
  real :: temp, diff
  real :: gleafltr_fr         !< fraction of gleafmas C falling as litter
  real :: ns2t_nleaf_ratio    !< ratio of non-structural to total N leaf pools for individual PFTs
  real :: ns2t_nstem_ratio    !< ratio of non-structural to total N stem pools for individual PFTs
  real :: ns2t_nroot_ratio    !< ratio of non-structural to total N root pools for individual PFTs
  real :: ns2t_cleaf_ratio    !< ratio of non-structural to total C leaf pools for individual PFTs
  real :: ngleafmas_resorped  !< resorped N from leaves in fall to be allocated to stem and roots
  real :: nstemns2t           !< temporary ratio for non-structural to total S pool
  real :: nrootns2t           !< temporary ratio for non-structural to total R pool
  real :: ns_r2sr             !< temporary ratio for non-structural S to non-structural S+R pools
  real :: ns_s2sr             !< temporary ratio for non-structural R to non-structural S+R pools
  real,dimension(ilg,icc) :: nlitrveg_l        !< leaf N litterfall (\f$g N/m^2 day\f$)
  real,dimension(ilg,icc) :: nre_allocveg_sr2l !< total N to be reallocated from S and R to L during leaf out (\f$g N/m^2 day\f$)
  real,dimension(ilg,icc) :: naleaf            !< reduced allocation to leaves (\f$g N/m^2 day\f$)
  real,dimension(ilg,icc) :: nastem            !< reduced allocation to stem (\f$g N/m^2 day\f$)
  real,dimension(ilg,icc) :: naroot            !< reduced allocation to root (\f$g N/m^2 day\f$)
  real,dimension(ilg,icc) :: ngleafmas_in      !< incoming green leaf N mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,icc) :: nstemmass_in      !< incoming stem N mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,icc) :: nrootmass_in      !< incoming root N mass before being updated (\f$g N/m^2\f$)
  real,dimension(ilg,icc) :: ncrespveg_l       !< total leaf nitrogen resorped back to S & R to compensate for C respiration during -ve netchange (\f$g N/m^2 day\f$)
  real,dimension(ilg,icc) :: ncrespveg_s       !< leaf N resorped back to S to compensate for C respiration during -ve netchange (\f$g N/m^2 day\f$)
  real,dimension(ilg,icc) :: ncrespveg_r       !< leaf N resorped back to R to compensate for C respiration during -ve netchange (\f$g N/m^2 day\f$)
  real,dimension(ilg,icc) :: temp_ns           !< temporary variable to store N netchange associated with non-structural pools
  real,dimension(ilg,icc) :: temp_s            !< temporary variable to store N netchange associated with structural pools

  !-----

  ! Allocation of N:
  ! 1) N uptake to be divided into L, S and R in proportion to their demand or min C:N ratios
  ! 2) NO N aloocation to L during fall
  ! 3) resorp L nitrogen during fall
  ! 4) reallocate of N from S and R to L during leaf out period
  ! 5) ncrespveg_l = N flux generated when C respiration reduces C:N ratio.

  !
  diff = 0.0
  temp = 0.0
  gleafltr_fr = 0.0
  ngleafmas_resorped = 0.0
  ns2t_nleaf_ratio = 0.0
  ns2t_nstem_ratio = 0.0
  ns2t_nroot_ratio = 0.0
  ns2t_cleaf_ratio = 0.0
  !
  do i = il1,il2
     do j = 1,icc
        pftkind = ctempfts(j)
        temp_ns(i,j) = 0.0
        temp_s(i,j) = 0.0
        naleaf(i,j) = 0.0
        nastem(i,j) = 0.0
        naroot(i,j) = 0.0
        nallocveg_l(i,j) = 0.0
        nallocveg_s(i,j) = 0.0
        nallocveg_r(i,j) = 0.0
        nlitrveg_l(i,j) = 0.0
        nntchveg_l(i,j) = 0.0
        nntchveg_s(i,j) = 0.0
        nntchveg_r(i,j) = 0.0
        ncrespveg_l(i,j) = 0.0
        ncrespveg_s(i,j) = 0.0
        ncrespveg_r(i,j) = 0.0
        nleafns2sveg(i,j) = 0.0
        nstemns2sveg(i,j) = 0.0
        nrootns2sveg(i,j) = 0.0
        ngleafmas_in(i,j) = 0.0
        nstemmass_in(i,j) = 0.0
        nrootmass_in(i,j) = 0.0
        nresorpedveg_s(i,j) = 0.0
        nresorpedveg_r(i,j) = 0.0
        nre_allocveg_sr2l(i,j) = 0.0
        nre_allocveg_s2l(i,j) = 0.0
        nre_allocveg_r2l(i,j) = 0.0
     end do ! loop 110
  end do ! loop 100
  !!
  do j = 1,icc ! loop 120
     pftkind = ctempfts(j)
     do i = il1,il2 ! loop 130

     !> 1) NITROGEN ALLOCATION: total N uptake will be distributed among L, S, R
        if (fcancmx(i,j) > 0.0) then

          !! A) in proportion to their demands:
          if (ndemandveg_wp_npp(i,j) > 0.0) then
             ! if ndemandveg_l/s/r(i,j) is zero then nallocveg_l/s/r(i,j) will be zero as well

             nallocveg_l(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j)) &
                                * (ndemandveg_l_npp(i,j) / ndemandveg_wp_npp(i,j))

             select case (pftkind)
             case ('NdlEvgTr','NdlDcdTr','BdlEvgTr','BdlDCoTr','BdlDDrTr','CropC3  ','CropC4  ')
                nallocveg_s(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j)) &
                                   * (ndemandveg_s_npp(i,j) / ndemandveg_wp_npp(i,j))
             case ('GrassC3 ','GrassC4 ')
                ! do nothing
             case default
                print * ,'Unknown CTEM PFT in nallocate ',pftkind
                call errorHandler('nallocate', - 1)
             end select

             nallocveg_r(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j)) &
                                * (ndemandveg_r_npp(i,j) / ndemandveg_wp_npp(i,j))

          !! B) in proportion to their minimum C:N ratios
          else

             select case (pftkind)

             case ('NdlEvgTr','NdlDcdTr','BdlEvgTr','BdlDCoTr','BdlDDrTr','CropC3  ','CropC4  ')

                 temp = (1. / c2n_lmin(sort(j))) + (1. / c2n_smin(sort(j))) &
                        + (1. / c2n_rmin(sort(j)))

                 if (temp /= 0.0) then

                   if (gleafmas(i,j) == 0.0 .or. lfstatus(i,j) == 3 .or. lfstatus(i,j) == 4) then
                      nallocveg_l(i,j) = 0.0
                      temp = (1. / c2n_smin(sort(j))) + (1. / c2n_rmin(sort(j)))
                      if (temp /= 0.0) then
                         nallocveg_s(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j)) &
                                            * (1. / c2n_smin(sort(j))) / temp
                         nallocveg_r(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j)) &
                                            * (1. / c2n_rmin(sort(j))) / temp
                      end if
                   else
                      nallocveg_l(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j)) &
                                         * (1. / c2n_lmin(sort(j))) / temp
                      nallocveg_s(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j)) &
                                         * (1. / c2n_smin(sort(j))) / temp
                      nallocveg_r(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j)) &
                                         * (1. / c2n_rmin(sort(j))) / temp
                   end if

                 end if

             case ('GrassC3 ','GrassC4 ')

                 temp = (1. / c2n_lmin(sort(j))) + (1. / c2n_rmin(sort(j)))
                 if (temp /= 0.0) then
                   if (gleafmas(i,j) == 0.0 .or. lfstatus(i,j) == 3 .or. lfstatus(i,j) == 4) then
                      nallocveg_l(i,j) = 0.0
                      nallocveg_r(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j))
                   else
                      nallocveg_l(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j)) &
                                         * (1. / c2n_lmin(sort(j))) / temp
                      nallocveg_r(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j)) &
                                         * (1. / c2n_rmin(sort(j))) / temp
                   end if
                 end if

             case default
                print * ,'Unknown CTEM PFT in nallocate ',pftkind
                call errorHandler('nallocate', - 2)
             end select
             temp = 0.0

          end if !for ndemand/C:Nmin proportions

        end if !fcancmx

     !> 2) NO NITROGEN ALLOCATION TO LEAVES DURING LEAF FALL
     !! No allocation to leaves during fall season for dcd trees thus
     !! adjusting nallocveg_s and nallocveg_r.
     if (lfstatus(i,j) == 3  .and. nallocveg_l(i,j) /= 0.0) then

        select case (pftkind)

        case ('NdlDcdTr','BdlDCoTr','BdlDDrTr')

           nallocveg_l(i,j) = 0.0 ! no allocation to leaves during fall season

           ! Adjust nallocveg_s and nallocveg_r
           temp = ndemandveg_s_npp(i,j) + ndemandveg_r_npp(i,j)
           if (temp > 0.0) then
              nallocveg_s(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j)) &
                                 * ndemandveg_s_npp(i,j) / temp
              nallocveg_r(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j)) &
                                 * ndemandveg_r_npp(i,j) / temp
              temp = 0.0
           else
              ! Passive N uptake still has to be distributed between stem and root
              temp = nstemmass(i,j) + nrootmass(i,j)
              if (temp /= 0.0) then
                 nallocveg_s(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j)) &
                                    * nstemmass(i,j) / temp
                 nallocveg_r(i,j) = (nuptakeveg_nh4(i,j) + nuptakeveg_no3(i,j)) &
                                    * nrootmass(i,j) / temp
              end if
              temp = 0.0
           end if

        case ('NdlEvgTr','BdlEvgTr','CropC3  ','CropC4  ','GrassC3 ','GrassC4 ')
           ! do nothing
        case default
           print * ,'Unknown CTEM PFT in nallocate ',pftkind
           call errorHandler('nallocate', - 3)
        end select

     end if

     !> 3) RESORPTION OF LEAF NITROGEN DURING FALL
     !! leaf N resorption (i.e., reallocation of leaf N to stem and root during
     !! fall phenology mode) for deciduous trees is set to 54% (following
     !! Yasumura et al., 2005) of the total gleafmas N falling as litter.
     !! We might need to replace the fixed value of 54% in future by a time
     !! varying PFT-dependent resorption efficiency coefficient (nresorp_coeff)

     if (lfstatus(i,j) == 3) then

        select case (pftkind)

        case ('NdlDcdTr','BdlDCoTr','BdlDDrTr')

          !! Fraction of gleafmas C falling as litter
          if (gleafmas(i,j) /= 0.0) then
             gleafltr_fr = ((deltat / 963.62) * tltrleaf(i,j)) &
                            /gleafmas(i,j) !tltrleaf is converted to (kg C/m^2.day)
          end if

          !! Gleafmas N resorped back
          ngleafmas_resorped = nresorp_coeff(sort(j)) * gleafltr_fr &
                               * ngleafmas(i,j)

          !! Resorped N from leaves to be allocated to stem and roots
          !! in proportion to their existing pool sizes.
          !! For now, we use the following condition to allow resorption
          !! only after summer solstice and avoid it on occasions in the
          !! spring season when lfstatus becomes 3.
          temp = nstemmass_ns(i,j) + nrootmass_ns(i,j)
          if (ngleafmas_resorped > 0.0 .and. ( (radj(i) > 0. .and. iday >= 172) .or. &
                            (radj(i) < 0. .and. (iday >= 356 .or. iday <= 172)))) then
             if (temp > 0.0) then
                nresorpedveg_s(i,j) = ngleafmas_resorped * nstemmass_ns(i,j) / temp
                nresorpedveg_r(i,j) = ngleafmas_resorped * nrootmass_ns(i,j) / temp
                temp = 0.0
             else if (temp == 0.0) then
                ! since stem and root N pools are zero we can't proportionally
                ! split resorped N based on predetermined ratios
                nresorpedveg_s(i,j) = ngleafmas_resorped * 0.75
                nresorpedveg_r(i,j) = ngleafmas_resorped * 0.25
             end if
          end if

        case ('NdlEvgTr','BdlEvgTr','CropC3  ','CropC4  ','GrassC3 ','GrassC4 ')
           ! do nothing
        case default
           print * ,'Unknown CTEM PFT in nallocate ',pftkind
           call errorHandler('nallocate', - 4)
        end select

     end if ! for lfstatus(i,j)

     end do ! for i, loop 130
  end do ! for j, loop 120
  !
  !> 4) REALLOCATION OF N FROM STEM AND ROOTS TO LEAVES DURING LEAF OUT
  !! Similar to what we have done in C cycle for dcd trees and grasses,
  !! non-structural N will be reallocated from S and R to L during early
  !! spring (max. growth mode) in order to push out leaves faster, following observation.

  do j = 1,icc
     pftkind = ctempfts(j)
     do i = il1,il2

        if (lfstatus(i,j) == 1 .and. re_alloc_sr2l(i,j) > 0.0 .and. &
            ailcg(i,j) < lfthrs(i,j) .and. gleafmas(i,j) /= 0.0) then
            ! when C reallocation happens (in phenology subroutine), we reallocate N as well, without
            ! changing the current C:N ratio of leaves.
            if (c2nveg_l(i,j) /= 0.0) then
               nre_allocveg_sr2l(i,j) = re_alloc_sr2l(i,j) / c2nveg_l(i,j)
            else
               nre_allocveg_sr2l(i,j) = 0.0
            end if

            select case (pftkind)

            case ('NdlDcdTr','BdlDCoTr','BdlDDrTr') ! for dcd trees

              if (nstemmass(i,j) > 0.0 .and. nrootmass(i,j) > 0.0) then
                  nstemns2t = nstemmass_ns(i,j) / nstemmass(i,j)
                  nrootns2t = nrootmass_ns(i,j) / nrootmass(i,j)

                  if (nstemns2t < 1.0 .and. nrootns2t < 1.0) then
                      temp = nstemmass_ns(i,j) + nrootmass_ns(i,j)
                      if (temp /= 0.0) then
                        ns_s2sr = nstemmass_ns(i,j) / temp
                        ns_r2sr = nrootmass_ns(i,j) / temp
                        temp = 0.0
                      end if

                      if (nstemns2t > min_ns2t_s(sort(j)) &
                          .and. nrootns2t > min_ns2t_r(sort(j)) &
                          .and. nre_allocveg_sr2l(i,j) * ns_s2sr <= nstemmass_ns(i,j) &
                          .and. nre_allocveg_sr2l(i,j) * ns_r2sr <= nrootmass_ns(i,j)) then

                          nre_allocveg_s2l(i,j) = nre_allocveg_sr2l(i,j) * ns_s2sr
                          nre_allocveg_r2l(i,j) = nre_allocveg_sr2l(i,j) * ns_r2sr

                      else if (nstemns2t > min_ns2t_s(sort(j)) &
                          .and. nrootns2t <= min_ns2t_r(sort(j)) &
                          .and. nre_allocveg_sr2l(i,j) <= nstemmass_ns(i,j)) then

                          nre_allocveg_s2l(i,j) = nre_allocveg_sr2l(i,j)
                          nre_allocveg_r2l(i,j) = 0.0

                      else if (nstemns2t <= min_ns2t_s(sort(j)) &
                          .and. nrootns2t > min_ns2t_r(sort(j)) &
                          .and. nre_allocveg_sr2l(i,j) <= nrootmass_ns(i,j)) then

                          nre_allocveg_s2l(i,j) = 0.0
                          nre_allocveg_r2l(i,j) = nre_allocveg_sr2l(i,j)

                      else if (nstemns2t <= min_ns2t_s(sort(j)) &
                          .and. nrootns2t <= min_ns2t_r(sort(j))) then

                          nre_allocveg_s2l(i,j) = 0.0
                          nre_allocveg_r2l(i,j) = 0.0

                      end if ! for {nstemns2t > min_ns2t_s ...}

                      nre_allocveg_sr2l(i,j) = nre_allocveg_s2l(i,j) + nre_allocveg_r2l(i,j)

                  end if ! for {nstemns2t < 1.0 ...}
              end if ! for {nstemmass(i,j) > 0.0 ...}

            case ('GrassC3 ','GrassC4 ') ! for grasses

              if (nrootmass(i,j) > 0.0) then
                  nrootns2t = nrootmass_ns(i,j) / nrootmass(i,j)

                  if (nrootns2t /= 1.0) then ! if it's not all non-structural

                     if (nrootns2t > min_ns2t_r(sort(j)) .and. &
                         nre_allocveg_sr2l(i,j) < nrootmass_ns(i,j)) then
                         nre_allocveg_s2l(i,j) = 0.0
                         nre_allocveg_r2l(i,j) = nre_allocveg_sr2l(i,j)
                     else
                         nre_allocveg_s2l(i,j) = 0.0
                         nre_allocveg_r2l(i,j) = 0.0
                     end if
                     nre_allocveg_sr2l(i,j) = nre_allocveg_s2l(i,j) + nre_allocveg_r2l(i,j)

                  end if

              end if ! for {nrootmass(i,j) > 0.0 ...}

            case ('NdlEvgTr','BdlEvgTr','CropC3  ','CropC4  ')
              ! do nothing

            case default
              print * ,'Unknown CTEM PFT in nallocate ',pftkind
              call errorHandler('nallocate', - 5)

            end select
        end if !for {lfstatus(i,j) == 1 ...}

     end do ! for i, loop 150
  end do ! for j, loop 140

  !> 5 ) ncrespveg_l = N flux generated when C respiration reduces C:N ratio.
  !! This situation is more apparent in leaf pool especially for the broad-leaf
  !! EVG trees during negative NPP when ntchlveg(i,j) becomes negative.
  !! As a solution, we relocate N from both non-structural and structural leaf pools
  !! to non-structural stem & root pools. It is not an unreasonable assumption to
  !! think of leaf as all being non-structural N.
  do j = 1,icc
     pftkind = ctempfts(j)
     do i = il1, il2

        if (ntchlveg(i,j) < 0.0 .and. c2nveg_l(i,j) < c2n_lmin(sort(j)) .and. &
            ngleafmas(i,j) > 0.0 .and. c2nveg_l(i,j) /= 0.0) then

            ncrespveg_l(i,j) = abs(ntchlveg(i,j) * deltat / 963.62) &
                               * 1000. / c2nveg_l(i,j)
            ncrespveg_l(i,j) = min(ncrespveg_l(i,j), ngleafmas(i,j))

            select case (pftkind)

            case ('GrassC3 ','GrassC4 ') ! for grasses

               ncrespveg_s(i,j) = 0.0
               ncrespveg_r(i,j) = ncrespveg_l(i,j)

            case ('NdlEvgTr','NdlDcdTr','BdlEvgTr','BdlDCoTr','BdlDDrTr','CropC3  ','CropC4  ')

               if (c2nveg_s(i,j) /= 0.0 .and. c2nveg_r(i,j) /= 0.0) then
                  temp = (1. / c2nveg_s(i,j)) + (1. / c2nveg_r(i,j))
                  ncrespveg_s(i,j) = ncrespveg_l(i,j) * ((1. / c2nveg_s(i,j)) / temp)
                  ncrespveg_r(i,j) = ncrespveg_l(i,j) * ((1. / c2nveg_r(i,j)) / temp)
               end if

            case default
               print * ,'Unknown CTEM PFT in nallocate ',pftkind
               call errorHandler('nallocate', - 6)
            end select
            temp = 0.0

        end if ! for {ntchlveg(i,j) < 0.0 ...}

     end do ! loop 170
  end do ! loop 160

  !> N netchange including all the above 5 allocation types
  do j = 1,icc
     do i = il1,il2

        nntchveg_l(i,j) = nallocveg_l(i,j) + nre_allocveg_s2l(i,j) &
                          + nre_allocveg_r2l(i,j) - nresorpedveg_s(i,j) &
                          - nresorpedveg_r(i,j) - ncrespveg_l(i,j)
        nntchveg_s(i,j) = nallocveg_s(i,j) - nre_allocveg_s2l(i,j) &
                          + nresorpedveg_s(i,j) + ncrespveg_s(i,j)
        nntchveg_r(i,j) = nallocveg_r(i,j) - nre_allocveg_r2l(i,j) &
                          + nresorpedveg_r(i,j) + ncrespveg_r(i,j)

    end do ! loop 190
  end do ! loop 180

  !> Updating pools and checking the mass conservation
  !! 1) N GREEN LEAF MASS
  do j = 1,icc
     pftkind = ctempfts(j)
     do i = il1,il2
       select case (pftkind)
       case ('NdlEvgTr','NdlDcdTr','BdlEvgTr','BdlDCoTr','BdlDDrTr',&
              'CropC3  ','CropC4  ','GrassC3 ','GrassC4 ')
         ngleafmas_in(i,j) = ngleafmas(i,j) !to check the balance

         if (ngleafmas(i,j) /= 0.0)  ns2t_nleaf_ratio = ngleafmas_ns(i,j) / ngleafmas(i,j)

         !! Nitrogen from non-structural L pool to its structural counterpart
         if (nntchveg_l(i,j) > 0.0) nleafns2sveg(i,j) = 16. * nntchveg_l(i,j) * &
                                    max(0., ns2t_nleaf_ratio - min_ns2t_l(sort(j)))

         !! A) preventing negative ngleafmas_ns(i,j) resulting from negative
         !! nntchveg_l(i,j) during fall season for dcd trees
         if (lfstatus(i,j) == 3 .and. (pftkind == 'BdlDCoTr' .or. pftkind == 'BdlDDrTr' &
             .or. pftkind == 'NdlDcdTr ') .and. ngleafmas(i,j) > 0.0) then

            ! If it is fall for dcd species, L netchange (i.e., nntchveg_l) represents
            ! resorption and we cannot take it out of NS pool alone. It needs to come
            ! out of both S and NS nitrogen pools.
            temp_ns(i,j) = nntchveg_l(i,j) * (ngleafmas_ns(i,j) / ngleafmas(i,j))
            temp_s(i,j) = nntchveg_l(i,j) * (ngleafmas_s(i,j) / ngleafmas(i,j))

         !! B) preventing negative ngleafmas_ns(i,j) when nntchveg_l(i,j)
         !! and nleafns2sveg(i,j) are both positive and nntchveg_l(i,j) is
         !! less than nleafns2sveg(i,j)
         else if (nntchveg_l(i,j) > 0.0 .and. nntchveg_l(i,j) < nleafns2sveg(i,j) &
                  .and. nleafns2sveg(i,j) /= 0.0) then

            nleafns2sveg(i,j) = nntchveg_l(i,j)
            temp_ns(i,j) = nntchveg_l(i,j)
            temp_s(i,j) = 0.0

         !! C) preventing negative ngleafmas_ns(i,j) when ntchlveg(i,j) is negative
         !! and ncrespveg_l(i,j) is non-zero.
         else if (ntchlveg(i,j) < 0.0 .and. nntchveg_l(i,j) < 0.0 .and. &
                  nleafns2sveg(i,j) == 0.0 .and. ngleafmas(i,j) /= 0.0) then

            temp_ns(i,j) = nntchveg_l(i,j) * (ngleafmas_ns(i,j) / ngleafmas(i,j))
            temp_s(i,j) = nntchveg_l(i,j) * (ngleafmas_s(i,j) / ngleafmas(i,j))

         !! D) preventing negative ngleafmas_ns(i,j) when ntchlveg(i,j) and
         !! nntchveg_l(i,j) are both negative and ncrespveg_l(i,j) > 0
         else if (lfstatus(i,j) == 1 .and. ntchlveg(i,j) < 0.0 .and. &
                  nntchveg_l(i,j) < 0.0 .and. abs(ncrespveg_l(i,j)) > ngleafmas_ns(i,j)) then

            temp_ns(i,j) = nntchveg_l(i,j) * (ngleafmas_ns(i,j) / ngleafmas(i,j))
            temp_s(i,j)  = nntchveg_l(i,j) * (ngleafmas_s(i,j) / ngleafmas(i,j))

         !! E) normal situation
         else

            temp_ns(i,j) = nntchveg_l(i,j)
            temp_s(i,j) = 0.0

         end if

       case default
         print * ,'Unknown CTEM PFT in nallocate ',pftkind
         call errorHandler('nallocate', - 7)
       end select

       !! Updating ngleafmas pools
       ngleafmas_ns(i,j) = ngleafmas_ns(i,j) - nleafns2sveg(i,j) + temp_ns(i,j)
       ngleafmas_s(i,j) = ngleafmas_s(i,j) + nleafns2sveg(i,j) + temp_s(i,j)
       ngleafmas(i,j) = ngleafmas_ns(i,j) + ngleafmas_s(i,j)
       temp_ns(i,j) = 0.0
       temp_s(i,j) = 0.0

       if (ngleafmas_ns(i,j) < 0.0 .or. ngleafmas_s(i,j) < 0.0 .or. &
           ngleafmas(i,j) < 0.0) then
           write(*,*)'ngleafmas lt zero in nallocate.f90 at i=',i,' for pft=',j
           !write(*,*)'ngleafmas_ns = ',ngleafmas_ns(i,j)
           !write(*,*)'ngleafmas_s  = ',ngleafmas_s(i,j)
           !write(*,*)'ngleafmas    = ',ngleafmas(i,j)
           call errorHandler('nallocate', - 8)
       end if

       !! Checking mass conservation for ngleafmas(i,j)
       if ((ngleafmas_in(i,j) - ngleafmas(i,j) + nallocveg_l(i,j) &
            + nre_allocveg_s2l(i,j) + nre_allocveg_r2l(i,j) &
            - nresorpedveg_s(i,j) - nresorpedveg_r(i,j) &
            - ncrespveg_l(i,j)) > ntolerance .and. spinfast == 1) then
            write(*,*)'imbalance in ngleafmas pool in nallocate subroutine at (i)=',i,'pft=',j
            call errorHandler('nallocate', - 9)
       end if

     end do ! loop 210
  end do ! loop 200

  !> 2) N STEM MASS

  do j = 1,icc
     do i = il1,il2

       nstemmass_in(i,j) = nstemmass(i,j) !to check the balance

       if (nstemmass(i,j) > 0.0) ns2t_nstem_ratio = nstemmass_ns(i,j) / nstemmass(i,j)

       !! N flux from non-structural S pool to its structural counterpart
       if (nntchveg_s(i,j) > 0.0) nstemns2sveg(i,j) = 16. * nntchveg_s(i,j) * &
                                  max(0., ns2t_nstem_ratio - min_ns2t_s(sort(j)))

       !! A) preventing negative nstemmass_ns(i,j) resulting from negative nntchveg_s(i,j)
       !! and zero nstemns2sveg(i,j)
       if (nntchveg_s(i,j) < 0.0 .and. nstemns2sveg(i,j) == 0.0 .and. &
           nstemmass(i,j) > 0.0 .and. (nstemmass_ns(i,j) + nntchveg_s(i,j)) < 0.0)  then

          if ( (nstemmass_ns(i,j) + nntchveg_s(i,j) * nstemmass_ns(i,j) / nstemmass(i,j)) >= 0.0 .and. &
               (nstemmass_s(i,j) + nntchveg_s(i,j) * nstemmass_s(i,j) / nstemmass(i,j)) >= 0.0 ) then

              temp_ns(i,j) = nntchveg_s(i,j) * (nstemmass_ns(i,j) / nstemmass(i,j))
              temp_s(i,j) = nntchveg_s(i,j) * (nstemmass_s(i,j) / nstemmass(i,j))

          else
              nre_allocveg_s2l(i,j) = nstemmass(i,j)
              nre_allocveg_sr2l(i,j) = nre_allocveg_s2l(i,j) + nre_allocveg_r2l(i,j)
              nntchveg_s(i,j) = nallocveg_s(i,j) - nre_allocveg_s2l(i,j) + nresorpedveg_s(i,j) + ncrespveg_s(i,j)
              temp_ns(i,j) = nntchveg_s(i,j) * (nstemmass_ns(i,j) / nstemmass(i,j))
              temp_s(i,j) = nntchveg_s(i,j) * (nstemmass_s(i,j) / nstemmass(i,j))
          endif

       !! B) preventing negative nstemmass_ns(i,j) when nntchveg_s(i,j) & nstemns2sveg(i,j)
       !! are both positive  and nntchveg_s(i,j) < nstemns2sveg(i,j)
       else if (nntchveg_s(i,j) > 0.0 .and. nntchveg_s(i,j) < nstemns2sveg(i,j)) then

          nstemns2sveg(i,j) = nntchveg_s(i,j)
          temp_ns(i,j) = nntchveg_s(i,j)
          temp_s(i,j) = 0.0

       !! C) normal situation
       else

          temp_ns(i,j) = nntchveg_s(i,j)
          temp_s(i,j) = 0.0

       end if

       nstemmass_ns(i,j) = nstemmass_ns(i,j) - nstemns2sveg(i,j) + temp_ns(i,j)
       nstemmass_s(i,j) = nstemmass_s(i,j)  + nstemns2sveg(i,j) + temp_s(i,j)
       nstemmass(i,j) = nstemmass_ns(i,j) + nstemmass_s(i,j)
       temp_ns(i,j) = 0.0
       temp_s(i,j) = 0.0


       if (nstemmass_ns(i,j) < 0.0 .and. abs(nstemmass_ns(i,j)) < 1.E-10) then
          nstemmass_ns(i,j) = 0.0
          nstemmass(i,j) = nstemmass_s(i,j)
       end if
       if (nstemmass_s(i,j) < 0.0 .and. abs(nstemmass_s(i,j)) < 1.E-10) then
          nstemmass_s(i,j) = 0.0
          nstemmass(i,j) = nstemmass_ns(i,j)
       end if

       !
       if (nstemmass_ns(i,j) < 0.0 .or. nstemmass_s(i,j) < 0.0 .or. nstemmass(i,j) < 0.0) then
           write(*,*)'nstemmass_ns lt zero in nallocate.f90 at i=',i,' for pft=',j
           ! write(*,*)'nstemmass_ns = ',nstemmass_ns(i,j)
           ! write(*,*)'nstemmass_s  = ',nstemmass_s(i,j)
           ! write(*,*)'nstemmass    = ',nstemmass(i,j)
           call errorHandler('nallocate', - 10)
       end if

       !! Checking mass conservation for nstemmass(i,j)
       if ((nstemmass_in(i,j) - nstemmass(i,j) + nallocveg_s(i,j) &
            - nre_allocveg_s2l(i,j) + nresorpedveg_s(i,j) &
            + ncrespveg_s(i,j)) > ntolerance .and. spinfast == 1) then
            write(*,*)'imbalance in nstemmass pool in nallocate subroutine at (i)=',i,'pft=',j
            call errorHandler('nallocate', - 11)
       end if

     end do ! loop 230
  end do ! loop 220

  !> 3) N ROOT MASS

  do j = 1,icc
     pftkind = ctempfts(j)
     do i = il1,il2

       nrootmass_in(i,j) = nrootmass(i,j) !to check the balance

       ! ratio of non-structural to total root pool
       if (nrootmass(i,j) > 0.0) ns2t_nroot_ratio = nrootmass_ns(i,j) / nrootmass(i,j)

       !! N flux from non-structural R pool to its structural counterpart
       if (nntchveg_r(i,j) > 0.0) nrootns2sveg(i,j) = 16. * nntchveg_r(i,j) * &
                                  max(0., ns2t_nroot_ratio - min_ns2t_r(sort(j)))

       !! A) preventing negative nrootmass_ns(i,j) resulting from negative
       !! nntchveg_r(i,j) & zero nrootns2sveg(i,j)
       if (nntchveg_r(i,j) < 0.0 .and. nrootns2sveg(i,j) == 0.0 .and. &
           nrootmass(i,j) > 0.0 .and. (nrootmass_ns(i,j) + nntchveg_r(i,j)) < 0.0)  then

          if ((nrootmass_ns(i,j) + nntchveg_r(i,j) * nrootmass_ns(i,j) / nrootmass(i,j)) >= 0.0 .and. &
              (nrootmass_s(i,j) + nntchveg_r(i,j) * nrootmass_s(i,j) / nrootmass(i,j)) >= 0.0 ) then
              temp_ns(i,j) = nntchveg_r(i,j) * (nrootmass_ns(i,j) / nrootmass(i,j))
              temp_s(i,j) = nntchveg_r(i,j) * (nrootmass_s(i,j) / nrootmass(i,j))
          else
              nre_allocveg_r2l(i,j) = nrootmass(i,j)
              nre_allocveg_sr2l(i,j) = nre_allocveg_s2l(i,j) + nre_allocveg_r2l(i,j)
              nntchveg_r(i,j) = nallocveg_r(i,j) - nre_allocveg_r2l(i,j) + nresorpedveg_r(i,j) + ncrespveg_r(i,j)
              temp_ns(i,j) = nntchveg_r(i,j) * (nrootmass_ns(i,j) / nrootmass(i,j))
              temp_s(i,j) = nntchveg_r(i,j) * (nrootmass_s(i,j) / nrootmass(i,j))
          end if

       !! B) preventing negative nrootmass_ns(i,j) when nntchveg_r(i,j) & nrootns2sveg(i,j)
       !! are both positive and nntchveg_r(i,j) < nrootns2sveg(i,j)
       else if (nntchveg_r(i,j) > 0.0 .and. nntchveg_r(i,j) < nrootns2sveg(i,j)) then

          nrootns2sveg(i,j) = nntchveg_r(i,j)
          temp_ns(i,j) = nntchveg_r(i,j)
          temp_s(i,j) = 0.0

       !! C) normal situation
       else

        temp_ns(i,j) = nntchveg_r(i,j)
        temp_s(i,j) = 0.0

       end if

       nrootmass_ns(i,j) = nrootmass_ns(i,j) - nrootns2sveg(i,j) + temp_ns(i,j)
       nrootmass_s(i,j) = nrootmass_s(i,j) + nrootns2sveg(i,j) + temp_s(i,j)
       nrootmass(i,j) = nrootmass_ns(i,j) + nrootmass_s(i,j)
       temp_ns(i,j) = 0.0
       temp_s(i,j) = 0.0

      if (nrootmass_ns(i,j) < 0.0 .and. abs(nrootmass_ns(i,j)) < 1.E-10) then
         nrootmass_ns(i,j) = 0.0
         nrootmass(i,j) = nrootmass_s(i,j)
      end if
      if (nrootmass_s(i,j) < 0.0 .and. abs(nrootmass_s(i,j)) < 1.E-10) then
         nrootmass_s(i,j) = 0.0
         nrootmass(i,j) = nrootmass_ns(i,j)
      end if

      if (nrootmass_ns(i,j) < 0.0 .or. nrootmass_s(i,j) < 0.0 .or. &
          nrootmass(i,j) < 0.0) then
         write(*,*)'nrootmass lt zero in nallocate.f90 at i=',i,' for pft=',j
         ! write(*,*)'nrootmass_ns(i,j)= ',nrootmass_ns(i,j)
         ! write(*,*)'nrootmass_s(i,j) = ',nrootmass_s(i,j)
         ! write(*,*)'nrootmass(i,j)   = ',nrootmass(i,j)
         call errorHandler('nallocate', - 12)
     end if

     !! Checking mass conservation for nrootmass(i,j)
     if ((nrootmass_in(i,j) - nrootmass(i,j) + nallocveg_r(i,j) &
         - nre_allocveg_r2l(i,j) + nresorpedveg_r(i,j) &
         + ncrespveg_r(i,j)) > ntolerance .and. spinfast == 1) then
          write(*,*)'imbalance in nrootmass pool in nallocate.f90 subroutine at (i)=',i,'pft=',j
          call errorHandler('nallocate', - 13)
     end if

     end do ! loop 250
  end do ! loop 240


  return
end subroutine nallocate
