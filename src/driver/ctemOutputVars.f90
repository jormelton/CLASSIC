!> \file
!> Contains the biogeochemistry-related temporal diagnostic type structures.
!! @author J. Melton
!! Variable types herein:
!!
!! 1. ctem_mo (ctem_monthly) - CTEM's variables monthly averaged (per pft)
!! 2. ctem_grd_mo (ctem_gridavg_monthly)  - CTEM's grid average monthly values
!! 3. ctem_tile_mo (ctem_tileavg_monthly) - CTEM's variables per tile monthly values
!! 4. ctem_yr (ctem_annual) - CTEM's average annual values (per PFT)
!! 5. ctem_grd_yr (ctem_gridavg_annual) - CTEM's grid average annual values
!! 6. ctem_tile_yr (ctem_tileavg_annual) - CTEM's variables per tile annual values

module ctemOutputVars

  ! S.R.C.    April 2022 - This module was modified to statically allocate these variables thus removing allocCtemVars

  ! J. Melton Apr 2015

  use classicParams,  only : nlat, nmos, ilg, ican, ignd, icp1, icc, iccp2, iccp1

  implicit none

  public :: resetMonthEnd   ! Resets monthly variables at month end in preparation for next month
  public :: resetYearEnd    ! Resets annual variables in preparation for next year
  public :: ctemOutputsDump ! Dumps all the ctemdump statevars for diagnostic purposes.

  !=================================================================================
  !> CTEM's variables monthly averaged (per pft)
  type ctem_monthly

    !     Tile-level monthly variables (denoted by name ending in "_mo_t")

    ! allocated with nlat, nmos, icc/iccp1/iccp2:

    real, dimension(nlat,nmos,icc) :: laimaxg_mo    !<
    real, dimension(nlat,nmos,icc) :: gleafmas_mo   !<
    real, dimension(nlat,nmos,icc) :: bleafmas_mo   !<
    real, dimension(nlat,nmos,icc) :: gleafmas_NS_mo !<
    real, dimension(nlat,nmos,icc) :: gleafmass_mo  !<
    real, dimension(nlat,nmos,icc) :: stemmass_mo   !<
    real, dimension(nlat,nmos,icc) :: stemmass_NS_mo !<
    real, dimension(nlat,nmos,icc) :: stemmasss_mo  !<
    real, dimension(nlat,nmos,icc) :: rootmass_mo   !<
    real, dimension(nlat,nmos,icc) :: rootmass_NS_mo !<
    real, dimension(nlat,nmos,icc) :: rootmasss_mo  !<    
    real, dimension(nlat,nmos,icc) :: rootdpth_mo   !<
    real, dimension(nlat,nmos,icc) :: litrfallveg_mo !<
    real, dimension(nlat,nmos,iccp2) :: humiftrsveg_mo !<
    real, dimension(nlat,nmos,icc) :: tltrleaf_mo !<
    real, dimension(nlat,nmos,icc) :: tltrstem_mo !<
    real, dimension(nlat,nmos,icc) :: tltrroot_mo !<
    real, dimension(nlat,nmos,icc) :: cc_mo        !<
    real, dimension(nlat,nmos,icc) :: mm_mo        !<
    real, dimension(nlat,nmos,icc) :: npp_mo        !<
    real, dimension(nlat,nmos,icc) :: gpp_mo        !<
    real, dimension(nlat,nmos,icc) :: vcmax0_mo     !<
    real, dimension(nlat,nmos,icc) :: vgbiomas_mo   !<
    real, dimension(nlat,nmos,icc) :: autores_mo    !<
    real, dimension(nlat,nmos,icc) :: soilres_mo    !<
    real, dimension(nlat,nmos,iccp1) :: totcmass_mo   !<
    real, dimension(nlat,nmos,iccp1) :: nep_mo        !<
    real, dimension(nlat,nmos,iccp1) :: nepCMIP_mo        !<
    real, dimension(nlat,nmos,iccp1) :: hetrores_mo   !<
    real, dimension(nlat,nmos,iccp1) :: nbp_mo        !<
    real, dimension(nlat,nmos,icc) :: fFireCVeg_mo  !<
    real, dimension(nlat,nmos,icc) :: fFireLitter_mo  !<
    real, dimension(nlat,nmos,icc) :: fFireCSoil_mo  !<
    real, dimension(nlat,nmos,icc) :: emit_co2_mo  !<
    real, dimension(nlat,nmos,icc) :: emit_co_mo   !<
    real, dimension(nlat,nmos,icc) :: emit_ch4_mo  !<
    real, dimension(nlat,nmos,icc) :: emit_nmhc_mo !<
    real, dimension(nlat,nmos,icc) :: emit_h2_mo   !<
    real, dimension(nlat,nmos,icc) :: emit_nox_mo  !<
    real, dimension(nlat,nmos,icc) :: emit_n2o_mo  !<
    real, dimension(nlat,nmos,icc) :: emit_nh3_mo  !<
    real, dimension(nlat,nmos,icc) :: emit_pm25_mo !<
    real, dimension(nlat,nmos,icc) :: emit_tpm_mo  !<
    real, dimension(nlat,nmos,icc) :: emit_tc_mo   !<
    real, dimension(nlat,nmos,icc) :: emit_bc_mo   !<
    real, dimension(nlat,nmos,icc) :: emit_oc_mo   !<
    real, dimension(nlat,nmos,icc) :: emit_so2_mo  !<
    real, dimension(nlat,nmos,icc) :: burnfrac_mo  !<
    real, dimension(nlat,nmos) :: timharvarea_mo   !<
    real, dimension(nlat,nmos) :: tileAge_mo   !<
    real, dimension(nlat,nmos,icc) :: bterm_mo     !<
    real, dimension(nlat,nmos,icc) :: mterm_mo     !<
    real, dimension(nlat,nmos,icc) :: smfuncveg_mo !<
    real, dimension(nlat,nmos,icc) :: drgtstrs_mo  !<
    real, dimension(nlat,nmos,ignd) :: betadrgt_mo !<

    real :: SRHrow_mo(nlat,nmos), &
                        isirow_mo(nlat,nmos), &
                        buirow_mo(nlat,nmos), &
                        fwirow_mo(nlat,nmos), &
                        ffmcrow_mo(nlat,nmos), &
                        dmcrow_mo(nlat,nmos), &
                        dcrow_mo(nlat,nmos)
    
    ! allocated with nlat, nmos, icc/iccp1/iccp2, ignd:

    real, dimension(nlat,nmos,iccp1) :: nh4_mass_mo    !<
    real, dimension(nlat,nmos,iccp1) :: no3_mass_mo    !<
    real, dimension(nlat,nmos,icc) :: ngleafmas_mo   !<
    real, dimension(nlat,nmos,icc) :: ngleafmas_NS_mo !<
    real, dimension(nlat,nmos,icc) :: ngleafmass_mo  !<
    real, dimension(nlat,nmos,icc) :: nbleafmas_mo   !<
    real, dimension(nlat,nmos,icc) :: nstemmass_mo   !<
    real, dimension(nlat,nmos,icc) :: nstemmass_NS_mo !<
    real, dimension(nlat,nmos,icc) :: nstemmasss_mo  !<
    real, dimension(nlat,nmos,icc) :: nrootmass_mo   !<
    real, dimension(nlat,nmos,icc) :: nrootmass_NS_mo !<
    real, dimension(nlat,nmos,icc) :: nrootmasss_mo  !<
    real, dimension(nlat,nmos,iccp2) :: nlitrmass_mo   !<
    real, dimension(nlat,nmos,iccp2) :: soilnmas_mo    !<
    real, dimension(nlat,nmos,icc) :: nvgbiomas_mo   !<
    real, dimension(nlat,nmos,iccp2,ignd) :: litrmass_mo   !<
    real, dimension(nlat,nmos,iccp2,ignd) :: soilcmas_mo   !<
    real, dimension(nlat,nmos,iccp2,ignd) :: litres_mo     !<
    real, dimension(nlat,nmos,iccp2,ignd) :: soilcres_mo   !<
    real, dimension(nlat,nmos,icc) :: leafns2s_mo      !<
    real, dimension(nlat,nmos,icc) :: stemns2s_mo      !<
    real, dimension(nlat,nmos,icc) :: rootns2s_mo      !<
    real, dimension(nlat,nmos,icc) :: re_alloc_s2l_mo  !<
    real, dimension(nlat,nmos,icc) :: re_alloc_r2l_mo  !<
    real, dimension(nlat,nmos,icc) :: re_alloc_sr2l_mo !<
    real, dimension(nlat,nmos,iccp1) :: bnf_tot_mo     !<
    real, dimension(nlat,nmos,iccp1) :: bnf_free_mo     !<
    real, dimension(nlat,nmos,icc) :: bnf_ant_mo     !<
    real, dimension(nlat,nmos,icc) :: bnf_nat_mo     !<
    real, dimension(nlat,nmos,icc) :: nstress_mo
    real, dimension(nlat,nmos,iccp1) :: nitrif_mo        !<
    real, dimension(nlat,nmos,iccp1) :: no_nit_mo        !<
    real, dimension(nlat,nmos,iccp1) :: no_denit_mo      !<
    real, dimension(nlat,nmos,iccp1) :: no_nitdenit_mo   !<
    real, dimension(nlat,nmos,iccp1) :: n2o_nit_mo       !<
    real, dimension(nlat,nmos,iccp1) :: n2o_denit_mo     !<
    real, dimension(nlat,nmos,iccp1) :: n2o_nitdenit_mo  !<
    real, dimension(nlat,nmos,iccp1) :: n2_denit_mo      !<
    real, dimension(nlat,nmos,iccp1) :: nvol_mo          !<
    real, dimension(nlat,nmos,iccp1) :: nleach_mo        !<
    real, dimension(nlat,nmos,iccp1) :: appl_fert_mo     !<
    real, dimension(nlat,nmos,iccp1) :: ndep_nh4_mo      !<
    real, dimension(nlat,nmos,iccp1) :: ndep_no3_mo      !<
    real, dimension(nlat,nmos,icc) :: ndemand_wp_npp_mo!<
    real, dimension(nlat,nmos,icc) :: nuptake_p_nh4_mo !<
    real, dimension(nlat,nmos,icc) :: nuptake_p_no3_mo !<
    real, dimension(nlat,nmos,icc) :: nuptake_a_actl_nh4_mo !<
    real, dimension(nlat,nmos,icc) :: nuptake_a_actl_no3_mo !<
    real, dimension(nlat,nmos,icc) :: nuptake_mo !<
    real, dimension(nlat,nmos,icc) :: nleafns2s_mo     !<
    real, dimension(nlat,nmos,icc) :: nstemns2s_mo     !<
    real, dimension(nlat,nmos,icc) :: nrootns2s_mo     !<
    real, dimension(nlat,nmos,icc) :: nalloc_l_mo      !<
    real, dimension(nlat,nmos,icc) :: nalloc_s_mo      !<
    real, dimension(nlat,nmos,icc) :: nalloc_r_mo      !<
    real, dimension(nlat,nmos,icc) :: nresorped_s_mo   !<
    real, dimension(nlat,nmos,icc) :: nresorped_r_mo   !<
    real, dimension(nlat,nmos,icc) :: nre_alloc_s2l_mo !<
    real, dimension(nlat,nmos,icc) :: nre_alloc_r2l_mo !<
    real, dimension(nlat,nmos,icc) :: nlitr_l_mo       !<
    real, dimension(nlat,nmos,icc) :: nlitr_s_mo       !<
    real, dimension(nlat,nmos,icc) :: nlitr_r_mo       !<
    real, dimension(nlat,nmos,icc) :: nlitr_mo       !<
    real, dimension(nlat,nmos,icc) :: gl2bl_grass_nflux_mo !<
    real, dimension(nlat,nmos,icc) :: c2n_l_mo         !<
    real, dimension(nlat,nmos,icc) :: c2n_s_mo         !<
    real, dimension(nlat,nmos,icc) :: c2n_r_mo         !<
    real, dimension(nlat,nmos,icc) :: c2n_wp_mo        !<
    real, dimension(nlat,nmos,iccp1) :: c2n_litr_mo      !<
    real, dimension(nlat,nmos,iccp1) :: c2n_humus_mo     !<
    real, dimension(nlat,nmos,iccp1) :: nhumtrs_mo       !<
    real, dimension(nlat,nmos,iccp1) :: nmineral_litr_mo !<
    real, dimension(nlat,nmos,iccp1) :: nmineral_humus_mo!<
    real, dimension(nlat,nmos,iccp1) :: nimmobil_nh4_mo  !<
    real, dimension(nlat,nmos,iccp1) :: nimmobil_no3_mo  !<
    real, dimension(nlat,nmos,iccp1) :: netnmineral_mo   !<
    real, dimension(nlat,nmos,iccp1) :: fNnetland_mo     !<
    real, dimension(nlat,nmos,icc) :: tracerStemMass_mo    
    real, dimension(nlat,nmos,icc) :: tracerGLeafMass_mo   
    real, dimension(nlat,nmos,icc) :: tracerRootMass_mo    
    real, dimension(nlat,nmos,iccp2,ignd) :: tracerLitrMass_mo    
    real, dimension(nlat,nmos,iccp2,ignd) :: tracerSoilCMass_mo   

  end type ctem_monthly

  type (ctem_monthly), save, target :: ctem_mo

  !=================================================================================
  !> CTEM's grid average monthly values
  type ctem_gridavg_monthly

    !  Grid averaged monthly variables (denoted by name ending in "_mo_g")

    ! allocated with nlat:
    real, dimension(nlat) :: laimaxg_mo_g  !<
    real, dimension(nlat) :: gleafmas_mo_g !<
    real, dimension(nlat) :: bleafmas_mo_g !<
    real, dimension(nlat) :: gleafmas_NS_mo_g !<
    real, dimension(nlat) :: gleafmass_mo_g !<
    real, dimension(nlat) :: stemmass_mo_g !<
    real, dimension(nlat) :: stemmass_NS_mo_g !<
    real, dimension(nlat) :: stemmasss_mo_g  !<
    real, dimension(nlat) :: rootmass_mo_g !<
    real, dimension(nlat) :: rootmass_NS_mo_g  !<
    real, dimension(nlat) :: rootmasss_mo_g   !<
    real, dimension(nlat) :: nh4_mass_mo_g    !<
    real, dimension(nlat) :: no3_mass_mo_g    !<
    real, dimension(nlat) :: ngleafmas_mo_g   !<
    real, dimension(nlat) :: ngleafmas_NS_mo_g !<
    real, dimension(nlat) :: ngleafmass_mo_g  !<
    real, dimension(nlat) :: nbleafmas_mo_g   !<
    real, dimension(nlat) :: nstemmass_mo_g   !<
    real, dimension(nlat) :: nstemmass_NS_mo_g !<
    real, dimension(nlat) :: nstemmasss_mo_g  !<
    real, dimension(nlat) :: nrootmass_mo_g   !<
    real, dimension(nlat) :: nrootmass_NS_mo_g !<
    real, dimension(nlat) :: nrootmasss_mo_g  !<
    real, dimension(nlat) :: nlitrmass_mo_g   !<
    real, dimension(nlat) :: soilnmas_mo_g    !<
    real, dimension(nlat) :: nvgbiomas_mo_g   !<

    real, dimension(nlat) :: litrfall_mo_g !<
    real, dimension(nlat) :: humiftrs_mo_g !<
    real, dimension(nlat) :: tltrleaf_mo_g !<
    real, dimension(nlat) :: tltrstem_mo_g !<
    real, dimension(nlat) :: tltrroot_mo_g !<
    real, dimension(nlat) :: npp_mo_g      !<
    real, dimension(nlat) :: gpp_mo_g      !<
    real, dimension(nlat) :: vcmax0_mo_g   !<
    real, dimension(nlat) :: nep_mo_g      !<
    real, dimension(nlat) :: nepCMIP_mo_g      !<
    real, dimension(nlat) :: nbp_mo_g      !<
    real, dimension(nlat) :: hetrores_mo_g !<
    real, dimension(nlat) :: autores_mo_g  !<
    real, dimension(nlat) :: soilres_mo_g  !<
    real, dimension(nlat) :: vgbiomas_mo_g !<
    real, dimension(nlat) :: totcmass_mo_g !<
    real, dimension(nlat) :: fFireCVeg_mo_g  !<
    real, dimension(nlat) :: fFireLitter_mo_g  !<
    real, dimension(nlat) :: fFireCSoil_mo_g  !<
    real, dimension(nlat) :: emit_co2_mo_g !<
    real, dimension(nlat) :: emit_co_mo_g  !<
    real, dimension(nlat) :: emit_ch4_mo_g !<
    real, dimension(nlat) :: emit_nmhc_mo_g !<
    real, dimension(nlat) :: emit_h2_mo_g  !<
    real, dimension(nlat) :: emit_nox_mo_g !<
    real, dimension(nlat) :: emit_n2o_mo_g !<
    real, dimension(nlat) :: emit_nh3_mo_g !<    
    real, dimension(nlat) :: emit_pm25_mo_g !<
    real, dimension(nlat) :: emit_tpm_mo_g !<
    real, dimension(nlat) :: emit_tc_mo_g  !<
    real, dimension(nlat) :: emit_bc_mo_g  !<
    real, dimension(nlat) :: emit_oc_mo_g  !<
    real, dimension(nlat) :: emit_so2_mo_g !<
    real, dimension(nlat) :: smfuncveg_mo_g !<
    real, dimension(nlat) :: drgtstrs_mo_g !<
    real, dimension(nlat) :: betadrgt_mo_g !<

    real :: SRHrow_mo_g(nlat), &
                        isirow_mo_g(nlat), &
                        buirow_mo_g(nlat), &
                        fwirow_mo_g(nlat), &
                        ffmcrow_mo_g(nlat), &
                        dmcrow_mo_g(nlat), &
                        dcrow_mo_g(nlat)
    real, dimension(nlat) :: luc_emc_mo_g  !<
    real, dimension(nlat) :: lucltrin_mo_g !<
    real, dimension(nlat) :: lucsocin_mo_g !<
    real, dimension(nlat) :: luc_emcn_mo_g  !<
    real, dimension(nlat) :: lucltrinn_mo_g !<
    real, dimension(nlat) :: lucsocinn_mo_g !<
    real, dimension(nlat) :: burnfrac_mo_g !<
    real, dimension(nlat) :: timharvarea_mo_g !<
    real, dimension(nlat) :: tileAge_mo_g !<
    real, dimension(nlat) :: bterm_mo_g    !<
    real, dimension(nlat) :: lterm_mo_g    !<
    real, dimension(nlat) :: mterm_mo_g    !<
    real, dimension(nlat) :: ch4WetSpec_mo_g  !<
    real, dimension(nlat) :: wetfdyn_mo_g  !<
    real, dimension(nlat) :: wetfpres_mo_g  !<
    real, dimension(nlat) :: ch4WetDyn_mo_g  !<
    real, dimension(nlat) :: ch4soills_mo_g !<
    real, dimension(nlat) :: cProduct_mo_g          !< Carbon in the LUC product pools (litter and soil C iccp2 position) \f$[kg C m^{-2}]\f$
    real, dimension(nlat) :: nProduct_mo_g          !< Nitrogen in the LUC product pools (litter and soil N iccp2 position) \f$[g N m^{-2}]\f$
    real, dimension(nlat) :: fProductDecomp_mo_g    !< Respiration of carbon from the LUC product pools (litter and soil C iccp2 position) \f$[kg C m^{-2} s^{-1}]\f$

    real, dimension(nlat) :: tracerStemMass_mo_g    
    real, dimension(nlat) :: tracerGLeafMass_mo_g  
    real, dimension(nlat) :: tracerRootMass_mo_g    
    real, dimension(nlat,ignd) :: tracerLitrMass_mo_g    
    real, dimension(nlat,ignd) :: tracerSoilCMass_mo_g   

    ! allocated with nlat, ignd:
    real, dimension(nlat,ignd) :: litrmass_mo_g !<
    real, dimension(nlat,ignd) :: soilcmas_mo_g !<
    real, dimension(nlat,ignd) :: litres_mo_g   !<
    real, dimension(nlat,ignd) :: soilcres_mo_g !<
    real, dimension(nlat) :: leafns2s_mo_g      !<
    real, dimension(nlat) :: stemns2s_mo_g      !<
    real, dimension(nlat) :: rootns2s_mo_g      !<
    real, dimension(nlat) :: re_alloc_s2l_mo_g  !<
    real, dimension(nlat) :: re_alloc_r2l_mo_g  !<
    real, dimension(nlat) :: re_alloc_sr2l_mo_g !<
    real, dimension(nlat) :: bnf_tot_mo_g     !<
    real, dimension(nlat) :: bnf_free_mo_g     !<
    real, dimension(nlat) :: bnf_ant_mo_g     !<
    real, dimension(nlat) :: bnf_nat_mo_g     !<
    real, dimension(nlat) :: nstress_mo_g
    real, dimension(nlat) :: nitrif_mo_g        !<
    real, dimension(nlat) :: no_nit_mo_g        !<
    real, dimension(nlat) :: no_denit_mo_g      !<
    real, dimension(nlat) :: no_nitdenit_mo_g   !<
    real, dimension(nlat) :: n2o_nit_mo_g       !<
    real, dimension(nlat) :: n2o_denit_mo_g     !<
    real, dimension(nlat) :: n2o_nitdenit_mo_g  !<
    real, dimension(nlat) :: n2_denit_mo_g      !<
    real, dimension(nlat) :: nvol_mo_g          !<
    real, dimension(nlat) :: nleach_mo_g        !<
    real, dimension(nlat) :: appl_fert_mo_g     !<
    real, dimension(nlat) :: ndep_nh4_mo_g      !<
    real, dimension(nlat) :: ndep_no3_mo_g      !<
    real, dimension(nlat) :: ndemand_wp_npp_mo_g!<
    real, dimension(nlat) :: nuptake_p_nh4_mo_g !<
    real, dimension(nlat) :: nuptake_p_no3_mo_g !<
    real, dimension(nlat) :: nuptake_a_actl_nh4_mo_g !<
    real, dimension(nlat) :: nuptake_a_actl_no3_mo_g !<
    real, dimension(nlat) :: nuptake_mo_g !<
    real, dimension(nlat) :: nleafns2s_mo_g     !<
    real, dimension(nlat) :: nstemns2s_mo_g     !<
    real, dimension(nlat) :: nrootns2s_mo_g     !<
    real, dimension(nlat) :: nalloc_l_mo_g      !<
    real, dimension(nlat) :: nalloc_s_mo_g      !<
    real, dimension(nlat) :: nalloc_r_mo_g      !<
    real, dimension(nlat) :: nresorped_s_mo_g   !<
    real, dimension(nlat) :: nresorped_r_mo_g   !<
    real, dimension(nlat) :: nre_alloc_s2l_mo_g !<
    real, dimension(nlat) :: nre_alloc_r2l_mo_g !<
    real, dimension(nlat) :: nlitr_l_mo_g       !<
    real, dimension(nlat) :: nlitr_s_mo_g       !<
    real, dimension(nlat) :: nlitr_r_mo_g       !<
    real, dimension(nlat) :: nlitr_mo_g       !<
    real, dimension(nlat) :: gl2bl_grass_nflux_mo_g !<
    real, dimension(nlat) :: c2n_l_mo_g         !<
    real, dimension(nlat) :: c2n_s_mo_g         !<
    real, dimension(nlat) :: c2n_r_mo_g         !<
    real, dimension(nlat) :: c2n_wp_mo_g        !<
    real, dimension(nlat) :: c2n_litr_mo_g      !<
    real, dimension(nlat) :: c2n_humus_mo_g     !<
    real, dimension(nlat) :: nhumtrs_mo_g       !<
    real, dimension(nlat) :: nmineral_litr_mo_g !<
    real, dimension(nlat) :: nmineral_humus_mo_g!<
    real, dimension(nlat) :: nimmobil_nh4_mo_g  !<
    real, dimension(nlat) :: nimmobil_no3_mo_g  !<
    real, dimension(nlat) :: netnmineral_mo_g   !<
    real, dimension(nlat) :: fNnetland_mo_g     !<

  end type ctem_gridavg_monthly

  type (ctem_gridavg_monthly), save, target :: ctem_grd_mo

  !=================================================================================
  !> CTEM's variables per tile monthly values
  type ctem_tileavg_monthly

    !     Tile-level monthly variables (denoted by name ending in "_mo_t")

    ! allocated with nlat, nmos:

    real, dimension(nlat,nmos) :: laimaxg_mo_t  !<
    real, dimension(nlat,nmos) :: gleafmas_mo_t    !<
    real, dimension(nlat,nmos) :: bleafmas_mo_t    !<
    real, dimension(nlat,nmos) :: gleafmas_NS_mo_t  !<
    real, dimension(nlat,nmos) :: gleafmass_mo_t   !<
    real, dimension(nlat,nmos) :: stemmass_mo_t !<
    real, dimension(nlat,nmos) :: stemmass_NS_mo_t  !<
    real, dimension(nlat,nmos) :: stemmasss_mo_t   !<
    real, dimension(nlat,nmos) :: rootmass_mo_t !<
    real, dimension(nlat,nmos) :: rootmass_NS_mo_t !<
    real, dimension(nlat,nmos) :: rootmasss_mo_t   !<
    real, dimension(nlat,nmos) :: litrfall_mo_t !<
    real, dimension(nlat,nmos) :: humiftrs_mo_t !<
    real, dimension(nlat,nmos) :: tltrleaf_mo_t !<
    real, dimension(nlat,nmos) :: tltrstem_mo_t !<
    real, dimension(nlat,nmos) :: tltrroot_mo_t !<

    real, dimension(nlat,nmos) :: npp_mo_t      !<
    real, dimension(nlat,nmos) :: gpp_mo_t      !<
    real, dimension(nlat,nmos) :: vcmax0_mo_t      !<
    real, dimension(nlat,nmos) :: vgbiomas_mo_t !<
    real, dimension(nlat,nmos) :: autores_mo_t  !<
    real, dimension(nlat,nmos) :: soilres_mo_t  !<
    real, dimension(nlat,nmos) :: totcmass_mo_t !<
    real, dimension(nlat,nmos) :: nh4_mass_mo_t    !<
    real, dimension(nlat,nmos) :: no3_mass_mo_t    !<
    real, dimension(nlat,nmos) :: ngleafmas_mo_t   !<
    real, dimension(nlat,nmos) :: ngleafmas_NS_mo_t !<
    real, dimension(nlat,nmos) :: ngleafmass_mo_t  !<
    real, dimension(nlat,nmos) :: nbleafmas_mo_t   !<
    real, dimension(nlat,nmos) :: nstemmass_mo_t   !<
    real, dimension(nlat,nmos) :: nstemmass_NS_mo_t !<
    real, dimension(nlat,nmos) :: nstemmasss_mo_t  !<
    real, dimension(nlat,nmos) :: nrootmass_mo_t   !<
    real, dimension(nlat,nmos) :: nrootmass_NS_mo_t !<
    real, dimension(nlat,nmos) :: nrootmasss_mo_t  !<
    real, dimension(nlat,nmos) :: nlitrmass_mo_t   !<
    real, dimension(nlat,nmos) :: soilnmas_mo_t    !<
    real, dimension(nlat,nmos) :: nvgbiomas_mo_t   !<
    real, dimension(nlat,nmos) :: nep_mo_t      !<
    real, dimension(nlat,nmos) :: nepCMIP_mo_t      !<
    real, dimension(nlat,nmos) :: hetrores_mo_t !<
    real, dimension(nlat,nmos) :: nbp_mo_t      !<
    real, dimension(nlat,nmos) :: fFireCVeg_mo_t  !<
    real, dimension(nlat,nmos) :: fFireLitter_mo_t  !<
    real, dimension(nlat,nmos) :: fFireCSoil_mo_t  !<
    real, dimension(nlat,nmos) :: emit_co2_mo_t !<
    real, dimension(nlat,nmos) :: emit_co_mo_t  !<
    real, dimension(nlat,nmos) :: emit_ch4_mo_t !<
    real, dimension(nlat,nmos) :: emit_nmhc_mo_t !<
    real, dimension(nlat,nmos) :: emit_h2_mo_t  !<
    real, dimension(nlat,nmos) :: emit_nox_mo_t !<
    real, dimension(nlat,nmos) :: emit_n2o_mo_t !<
    real, dimension(nlat,nmos) :: emit_nh3_mo_t !<
    real, dimension(nlat,nmos) :: emit_pm25_mo_t !<
    real, dimension(nlat,nmos) :: emit_tpm_mo_t !<
    real, dimension(nlat,nmos) :: emit_tc_mo_t  !<
    real, dimension(nlat,nmos) :: emit_bc_mo_t  !<
    real, dimension(nlat,nmos) :: emit_oc_mo_t  !<
    real, dimension(nlat,nmos) :: emit_so2_mo_t  !<
    real, dimension(nlat,nmos) :: burnfrac_mo_t !<
    real, dimension(nlat,nmos) :: timharvarea_mo_t !<
    real, dimension(nlat,nmos) :: tileAge_mo_t !<
    real, dimension(nlat,nmos) :: smfuncveg_mo_t !<
    real, dimension(nlat,nmos) :: drgtstrs_mo_t !<
    real, dimension(nlat,ignd) :: betadrgt_mo_l !<
    real, dimension(nlat,nmos) :: bterm_mo_t    !<
    real, dimension(nlat,nmos) :: luc_emc_mo_t  !<
    real, dimension(nlat,nmos) :: lterm_mo_t    !<
    real, dimension(nlat,nmos) :: lucsocin_mo_t !<
    real, dimension(nlat,nmos) :: mterm_mo_t    !<
    real, dimension(nlat,nmos) :: lucltrin_mo_t !<
    real, dimension(nlat,nmos) :: luc_emcn_mo_t  !<
    real, dimension(nlat,nmos) :: lucsocinn_mo_t !<
    real, dimension(nlat,nmos) :: lucltrinn_mo_t !<
    real, dimension(nlat,nmos) :: ch4WetSpec_mo_t  !<
    real, dimension(nlat,nmos) :: wetfdyn_mo_t  !<
    real, dimension(nlat,nmos) :: wetfpres_mo_t  !<
    real, dimension(nlat,nmos) :: ch4WetDyn_mo_t  !<
    real, dimension(nlat,nmos) :: ch4soills_mo_t !<
    real, dimension(nlat,nmos) :: wind_mo_t     !<
    real, dimension(nlat,nmos) :: fProductDecomp_mo_t    !< Respiration of carbon from the LUC product pools (litter and soil C iccp2 position) \f$[kg C m^{-2} s^{-1}]\f$

    ! allocated with nlat, nmos, ignd:
    real, dimension(nlat,nmos,ignd) :: litrmass_mo_t !<
    real, dimension(nlat,nmos,ignd) :: soilcmas_mo_t !<
    real, dimension(nlat,nmos,ignd) :: litres_mo_t   !<
    real, dimension(nlat,nmos,ignd) :: soilcres_mo_t !<
    real, dimension(nlat,nmos) :: leafns2s_mo_t      !<
    real, dimension(nlat,nmos) :: stemns2s_mo_t      !<
    real, dimension(nlat,nmos) :: rootns2s_mo_t      !<
    real, dimension(nlat,nmos) :: re_alloc_s2l_mo_t  !<
    real, dimension(nlat,nmos) :: re_alloc_r2l_mo_t  !<
    real, dimension(nlat,nmos) :: re_alloc_sr2l_mo_t !<
    real, dimension(nlat,nmos) :: bnf_tot_mo_t     !<
    real, dimension(nlat,nmos) :: bnf_free_mo_t     !<
    real, dimension(nlat,nmos) :: bnf_ant_mo_t     !<
    real, dimension(nlat,nmos) :: bnf_nat_mo_t     !<
    real, dimension(nlat,nmos) :: nstress_mo_t
    real, dimension(nlat,nmos) :: nitrif_mo_t        !<
    real, dimension(nlat,nmos) :: no_nit_mo_t        !<
    real, dimension(nlat,nmos) :: no_denit_mo_t      !<
    real, dimension(nlat,nmos) :: no_nitdenit_mo_t   !<
    real, dimension(nlat,nmos) :: n2o_nit_mo_t       !<
    real, dimension(nlat,nmos) :: n2o_denit_mo_t     !<
    real, dimension(nlat,nmos) :: n2o_nitdenit_mo_t  !<
    real, dimension(nlat,nmos) :: n2_denit_mo_t      !<
    real, dimension(nlat,nmos) :: nvol_mo_t          !<
    real, dimension(nlat,nmos) :: nleach_mo_t        !<
    real, dimension(nlat,nmos) :: appl_fert_mo_t     !<
    real, dimension(nlat,nmos) :: ndep_nh4_mo_t      !<
    real, dimension(nlat,nmos) :: ndep_no3_mo_t      !<
    real, dimension(nlat,nmos) :: ndemand_wp_npp_mo_t!<
    real, dimension(nlat,nmos) :: nuptake_p_nh4_mo_t !<
    real, dimension(nlat,nmos) :: nuptake_p_no3_mo_t !<
    real, dimension(nlat,nmos) :: nuptake_a_actl_nh4_mo_t !<
    real, dimension(nlat,nmos) :: nuptake_a_actl_no3_mo_t !<
    real, dimension(nlat,nmos) :: nuptake_mo_t !<
    real, dimension(nlat,nmos) :: nleafns2s_mo_t     !<
    real, dimension(nlat,nmos) :: nstemns2s_mo_t     !<
    real, dimension(nlat,nmos) :: nrootns2s_mo_t     !<
    real, dimension(nlat,nmos) :: nalloc_l_mo_t      !<
    real, dimension(nlat,nmos) :: nalloc_s_mo_t      !<
    real, dimension(nlat,nmos) :: nalloc_r_mo_t      !<
    real, dimension(nlat,nmos) :: nresorped_s_mo_t   !<
    real, dimension(nlat,nmos) :: nresorped_r_mo_t   !<
    real, dimension(nlat,nmos) :: nre_alloc_s2l_mo_t !<
    real, dimension(nlat,nmos) :: nre_alloc_r2l_mo_t !<
    real, dimension(nlat,nmos) :: nlitr_l_mo_t       !<
    real, dimension(nlat,nmos) :: nlitr_s_mo_t       !<
    real, dimension(nlat,nmos) :: nlitr_r_mo_t       !<
    real, dimension(nlat,nmos) :: nlitr_mo_t       !<
    real, dimension(nlat,nmos) :: gl2bl_grass_nflux_mo_t !<
    real, dimension(nlat,nmos) :: c2n_l_mo_t         !<
    real, dimension(nlat,nmos) :: c2n_s_mo_t         !<
    real, dimension(nlat,nmos) :: c2n_r_mo_t         !<
    real, dimension(nlat,nmos) :: c2n_wp_mo_t        !<
    real, dimension(nlat,nmos) :: c2n_litr_mo_t      !<
    real, dimension(nlat,nmos) :: c2n_humus_mo_t     !<
    real, dimension(nlat,nmos) :: nhumtrs_mo_t       !<
    real, dimension(nlat,nmos) :: nmineral_litr_mo_t !<
    real, dimension(nlat,nmos) :: nmineral_humus_mo_t!<
    real, dimension(nlat,nmos) :: nimmobil_nh4_mo_t  !<
    real, dimension(nlat,nmos) :: nimmobil_no3_mo_t  !<
    real, dimension(nlat,nmos) :: netnmineral_mo_t!<
    real, dimension(nlat,nmos) :: fNnetland_mo_t     !<

    real, dimension(nlat,nmos) :: tracerStemMass_mo_t    
    real, dimension(nlat,nmos) :: tracerGLeafMass_mo_t   
    real, dimension(nlat,nmos) :: tracerRootMass_mo_t    
    real, dimension(nlat,nmos,ignd) :: tracerLitrMass_mo_t    
    real, dimension(nlat,nmos,ignd) :: tracerSoilCMass_mo_t   

  end type ctem_tileavg_monthly

  type (ctem_tileavg_monthly), save, target :: ctem_tile_mo


  !=================================================================================
  !> CTEM's average annual values (per PFT)
  type ctem_annual

    ! c      Annual output for CTEM mosaic variables:
    ! c      (denoted by name ending in "_yr_m")
    !
    ! allocated with nlat, nmos, icc/iccp1/iccp2:

    real, dimension(nlat,nmos,icc) :: laimaxg_yr   !<
    real, dimension(nlat,nmos,icc) :: gleafmas_yr    !<
    real, dimension(nlat,nmos,icc) :: gleafmas_NS_yr  !<
    real, dimension(nlat,nmos,icc) :: gleafmass_yr   !<
    real, dimension(nlat,nmos,icc) :: bleafmas_yr    !<
    real, dimension(nlat,nmos,icc) :: stemmass_yr  !<
    real, dimension(nlat,nmos,icc) :: stemmass_NS_yr  !<
    real, dimension(nlat,nmos,icc) :: stemmasss_yr   !<
    real, dimension(nlat,nmos,icc) :: rootmass_yr  !<
    real, dimension(nlat,nmos,icc) :: rootmass_NS_yr  !<
    real, dimension(nlat,nmos,icc) :: rootmasss_yr   !<
    real, dimension(nlat,nmos,icc) :: cc_yr       !<
    real, dimension(nlat,nmos,icc) :: mm_yr       !<
    real, dimension(nlat,nmos,icc) :: npp_yr       !<
    real, dimension(nlat,nmos,icc) :: gpp_yr       !<
    real, dimension(nlat,nmos,icc) :: vcmax0_yr      !<
    real, dimension(nlat,nmos,icc) :: leafns2s_yr      !<
    real, dimension(nlat,nmos,icc) :: stemns2s_yr      !<
    real, dimension(nlat,nmos,icc) :: rootns2s_yr      !<
    real, dimension(nlat,nmos,icc) :: re_alloc_s2l_yr  !<
    real, dimension(nlat,nmos,icc) :: re_alloc_r2l_yr  !<
    real, dimension(nlat,nmos,icc) :: re_alloc_sr2l_yr !<
    real, dimension(nlat,nmos,icc) :: vgbiomas_yr  !<
    real, dimension(nlat,nmos,icc) :: autores_yr   !<
    real, dimension(nlat,nmos,icc) :: rmrveg_yr   !<
    real, dimension(nlat,nmos,iccp1) :: totcmass_yr !<
    real, dimension(nlat,nmos,iccp1) :: nh4_mass_yr     !<
    real, dimension(nlat,nmos,iccp1) :: no3_mass_yr     !<
    real, dimension(nlat,nmos,icc) :: ngleafmas_yr    !<
    real, dimension(nlat,nmos,icc) :: ngleafmas_NS_yr  !<
    real, dimension(nlat,nmos,icc) :: ngleafmass_yr   !<
    real, dimension(nlat,nmos,icc) :: nbleafmas_yr    !<
    real, dimension(nlat,nmos,icc) :: nstemmass_yr    !<
    real, dimension(nlat,nmos,icc) :: nstemmass_NS_yr  !<
    real, dimension(nlat,nmos,icc) :: nstemmasss_yr   !<
    real, dimension(nlat,nmos,icc) :: nrootmass_yr    !<
    real, dimension(nlat,nmos,icc) :: nrootmass_NS_yr  !<
    real, dimension(nlat,nmos,icc) :: nrootmasss_yr   !<
    real, dimension(nlat,nmos,iccp2) :: nlitrmass_yr    !<
    real, dimension(nlat,nmos,iccp2) :: soilnmas_yr     !<
    real, dimension(nlat,nmos,icc) :: nvgbiomas_yr    !<
    real, dimension(nlat,nmos,iccp1) :: nep_yr     !<
    real, dimension(nlat,nmos,iccp1) :: nepCMIP_yr     !<
    real, dimension(nlat,nmos,icc) :: litrfall_yr    !<
    real, dimension(nlat,nmos,iccp1) :: hetrores_yr !<
    real, dimension(nlat,nmos,iccp1) :: nbp_yr     !<
    real, dimension(nlat,nmos,icc) :: emit_co2_yr  !<
    real, dimension(nlat,nmos,icc) :: emit_co_yr   !<
    real, dimension(nlat,nmos,icc) :: emit_ch4_yr  !<
    real, dimension(nlat,nmos,icc) :: emit_nmhc_yr !<
    real, dimension(nlat,nmos,icc) :: emit_h2_yr   !<
    real, dimension(nlat,nmos,icc) :: emit_nox_yr  !<
    real, dimension(nlat,nmos,icc) :: emit_n2o_yr  !<
    real, dimension(nlat,nmos,icc) :: emit_nh3_yr  !<
    real, dimension(nlat,nmos,icc) :: emit_pm25_yr !<
    real, dimension(nlat,nmos,icc) :: emit_tpm_yr  !<
    real, dimension(nlat,nmos,icc) :: emit_tc_yr   !<
    real, dimension(nlat,nmos,icc) :: emit_bc_yr   !<
    real, dimension(nlat,nmos,icc) :: emit_oc_yr   !<
    real, dimension(nlat,nmos,icc) :: emit_so2_yr   !<
    real, dimension(nlat,nmos,icc) :: bterm_yr     !<
    real, dimension(nlat,nmos,icc) :: mterm_yr     !<
    real, dimension(nlat,nmos,icc) :: burnfrac_yr  !<
    real, dimension(nlat,nmos) :: timharvarea_yr   !<
    real, dimension(nlat,nmos) :: tileAge_yr !<
    real, dimension(nlat,nmos,icc) :: smfuncveg_yr !<
    real, dimension(nlat,nmos,icc) :: drgtstrs_yr  !<
    real, dimension(nlat,nmos,ignd) :: betadrgt_yr !<

    real :: SRHrow_yr(nlat,nmos), &
                        isirow_yr(nlat,nmos), &
                        buirow_yr(nlat,nmos), &
                        fwirow_yr(nlat,nmos), &
                        ffmcrow_yr(nlat,nmos), &
                        dmcrow_yr(nlat,nmos), &
                        dcrow_yr(nlat,nmos)
    real, dimension(nlat,nmos,icc) :: veghght_yr   !<
    real, dimension(nlat,nmos,icc) :: tracerGLeafMass_yr    !<
    real, dimension(nlat,nmos,icc) :: tracerStemMass_yr    !<
    real, dimension(nlat,nmos,icc) :: tracerRootMass_yr    !<

    ! allocated with nlat, nmos, iccp2, ignd:
    real, dimension(nlat,nmos,iccp2,ignd) :: litrmass_yr !<
    real, dimension(nlat,nmos,iccp2,ignd) :: soilcmas_yr !<
    real, dimension(nlat,nmos,iccp2,ignd) :: litres_yr  !<
    real, dimension(nlat,nmos,iccp2,ignd) :: soilcres_yr !<
    real, dimension(nlat,nmos,iccp2,ignd) :: tracerLitrMass_yr !<
    real, dimension(nlat,nmos,iccp2,ignd) :: tracerSoilCMass_yr !<
    real, dimension(nlat,nmos,iccp1) :: bnf_tot_yr   !<
    real, dimension(nlat,nmos,iccp1) :: bnf_free_yr   !<
    real, dimension(nlat,nmos,icc) :: bnf_ant_yr   !<
    real, dimension(nlat,nmos,icc) :: bnf_nat_yr   !<
    real, dimension(nlat,nmos,icc) :: nstress_yr
    real, dimension(nlat,nmos,iccp1) :: nitrif_yr      !<
    real, dimension(nlat,nmos,iccp1) :: no_nit_yr      !<
    real, dimension(nlat,nmos,iccp1) :: no_denit_yr    !<
    real, dimension(nlat,nmos,iccp1) :: no_nitdenit_yr !<
    real, dimension(nlat,nmos,iccp1) :: n2o_nit_yr     !<
    real, dimension(nlat,nmos,iccp1) :: n2o_denit_yr   !<
    real, dimension(nlat,nmos,iccp1) :: n2o_nitdenit_yr!<
    real, dimension(nlat,nmos,iccp1) :: n2_denit_yr    !<
    real, dimension(nlat,nmos,iccp1) :: nvol_yr        !<
    real, dimension(nlat,nmos,iccp1) :: nleach_yr      !<
    real, dimension(nlat,nmos,iccp1) :: appl_fert_yr   !<
    real, dimension(nlat,nmos,iccp1) :: ndep_nh4_yr    !<
    real, dimension(nlat,nmos,iccp1) :: ndep_no3_yr    !<
    real, dimension(nlat,nmos,icc) :: ndemand_wp_npp_yr     !<
    real, dimension(nlat,nmos,icc) :: nuptake_p_nh4_yr      !<
    real, dimension(nlat,nmos,icc) :: nuptake_p_no3_yr      !<
    real, dimension(nlat,nmos,icc) :: nuptake_a_actl_nh4_yr !<
    real, dimension(nlat,nmos,icc) :: nuptake_a_actl_no3_yr !<
    real, dimension(nlat,nmos,icc) :: nuptake_yr            !<
    real, dimension(nlat,nmos,icc) :: nleafns2s_yr     !<
    real, dimension(nlat,nmos,icc) :: nstemns2s_yr     !<
    real, dimension(nlat,nmos,icc) :: nrootns2s_yr     !<
    real, dimension(nlat,nmos,icc) :: nalloc_l_yr      !<
    real, dimension(nlat,nmos,icc) :: nalloc_s_yr      !<
    real, dimension(nlat,nmos,icc) :: nalloc_r_yr      !<
    real, dimension(nlat,nmos,icc) :: nresorped_s_yr   !<
    real, dimension(nlat,nmos,icc) :: nresorped_r_yr   !<
    real, dimension(nlat,nmos,icc) :: nre_alloc_s2l_yr !<
    real, dimension(nlat,nmos,icc) :: nre_alloc_r2l_yr !<
    real, dimension(nlat,nmos,icc) :: nlitr_l_yr       !<
    real, dimension(nlat,nmos,icc) :: nlitr_s_yr       !<
    real, dimension(nlat,nmos,icc) :: nlitr_r_yr       !<
    real, dimension(nlat,nmos,icc) :: nlitr_yr         !<
    real, dimension(nlat,nmos,icc) :: gl2bl_grass_nflux_yr !<
    real, dimension(nlat,nmos,icc) :: c2n_l_yr         !<
    real, dimension(nlat,nmos,icc) :: c2n_s_yr         !<
    real, dimension(nlat,nmos,icc) :: c2n_r_yr         !<
    real, dimension(nlat,nmos,icc) :: c2n_wp_yr        !<
    real, dimension(nlat,nmos,iccp1) :: c2n_litr_yr      !<
    real, dimension(nlat,nmos,iccp1) :: c2n_humus_yr     !<
    real, dimension(nlat,nmos,iccp1) :: nhumtrs_yr       !<
    real, dimension(nlat,nmos,iccp1) :: nmineral_litr_yr !<
    real, dimension(nlat,nmos,iccp1) :: nmineral_humus_yr!<
    real, dimension(nlat,nmos,iccp1) :: nimmobil_nh4_yr  !<
    real, dimension(nlat,nmos,iccp1) :: nimmobil_no3_yr  !<
    real, dimension(nlat,nmos,iccp1) :: netnmineral_yr   !<
    real, dimension(nlat,nmos,iccp1) :: fNnetland_yr     !<

  end type ctem_annual

  type (ctem_annual), save, target :: ctem_yr

  !=================================================================================
  !> CTEM's grid average annual values
  type ctem_gridavg_annual

    ! Annual output for CTEM grid-averaged variables:
    ! (denoted by name ending in "_yr_g")

    ! allocated with nlat:
    real, dimension(nlat) :: laimaxg_yr_g  !<
    real, dimension(nlat) :: gleafmas_yr_g    !<
    real, dimension(nlat) :: gleafmas_NS_yr_g  !<
    real, dimension(nlat) :: gleafmass_yr_g   !<
    real, dimension(nlat) :: bleafmas_yr_g    !<
    real, dimension(nlat) :: stemmass_yr_g !<
    real, dimension(nlat) :: stemmass_NS_yr_g  !<
    real, dimension(nlat) :: stemmasss_yr_g   !<
    real, dimension(nlat) :: rootmass_yr_g !<
    real, dimension(nlat) :: rootmass_NS_yr_g  !<
    real, dimension(nlat) :: rootmasss_yr_g   !<
    real, dimension(nlat) :: tracerGLeafMass_yr_g    !<
    real, dimension(nlat) :: tracerStemMass_yr_g    !<
    real, dimension(nlat) :: tracerRootMass_yr_g    !<
    real, dimension(nlat) :: nh4_mass_yr_g    !<
    real, dimension(nlat) :: no3_mass_yr_g    !<
    real, dimension(nlat) :: ngleafmas_yr_g   !<
    real, dimension(nlat) :: ngleafmas_NS_yr_g !<
    real, dimension(nlat) :: ngleafmass_yr_g  !<
    real, dimension(nlat) :: nbleafmas_yr_g   !<
    real, dimension(nlat) :: nstemmass_yr_g   !<
    real, dimension(nlat) :: nstemmass_NS_yr_g !<
    real, dimension(nlat) :: nstemmasss_yr_g  !<
    real, dimension(nlat) :: nrootmass_yr_g   !<
    real, dimension(nlat) :: nrootmass_NS_yr_g !<
    real, dimension(nlat) :: nrootmasss_yr_g  !<
    real, dimension(nlat) :: nlitrmass_yr_g   !<
    real, dimension(nlat) :: soilnmas_yr_g    !<
    real, dimension(nlat) :: nvgbiomas_yr_g   !<
    real, dimension(nlat) :: npp_yr_g      !<
    real, dimension(nlat) :: gpp_yr_g      !<
    real, dimension(nlat) :: vcmax0_yr_g        !<
    real, dimension(nlat) :: leafns2s_yr_g      !<
    real, dimension(nlat) :: stemns2s_yr_g      !<
    real, dimension(nlat) :: rootns2s_yr_g      !<
    real, dimension(nlat) :: re_alloc_s2l_yr_g  !<
    real, dimension(nlat) :: re_alloc_r2l_yr_g  !<
    real, dimension(nlat) :: re_alloc_sr2l_yr_g !<
    real, dimension(nlat) :: nep_yr_g      !<
    real, dimension(nlat) :: nepCMIP_yr_g      !<
    real, dimension(nlat) :: nbp_yr_g      !<
    real, dimension(nlat) :: hetrores_yr_g !<
    real, dimension(nlat) :: autores_yr_g  !<
    real, dimension(nlat) :: rmrveg_yr_g  !<
    real, dimension(nlat) :: litrfall_yr_g    !<
    real, dimension(nlat) :: vgbiomas_yr_g !<
    real, dimension(nlat) :: totcmass_yr_g !<
    real, dimension(nlat) :: emit_co2_yr_g !<
    real, dimension(nlat) :: emit_co_yr_g  !<
    real, dimension(nlat) :: emit_ch4_yr_g !<
    real, dimension(nlat) :: emit_nmhc_yr_g !<
    real, dimension(nlat) :: emit_h2_yr_g  !<
    real, dimension(nlat) :: emit_nox_yr_g !<
    real, dimension(nlat) :: emit_n2o_yr_g !<
    real, dimension(nlat) :: emit_nh3_yr_g !<
    real, dimension(nlat) :: emit_pm25_yr_g !<
    real, dimension(nlat) :: emit_tpm_yr_g !<
    real, dimension(nlat) :: emit_tc_yr_g  !<
    real, dimension(nlat) :: emit_bc_yr_g  !<
    real, dimension(nlat) :: emit_oc_yr_g  !<
    real, dimension(nlat) :: emit_so2_yr_g  !<
    real, dimension(nlat) :: smfuncveg_yr_g !<
    real, dimension(nlat) :: drgtstrs_yr_g !<
    real, dimension(nlat) :: betadrgt_yr_g !<
    real :: SRHrow_yr_g(nlat), &
                        isirow_yr_g(nlat), &
                        buirow_yr_g(nlat), &
                        fwirow_yr_g(nlat), &
                        ffmcrow_yr_g(nlat), &
                        dmcrow_yr_g(nlat), &
                        dcrow_yr_g(nlat)    
    real, dimension(nlat) :: luc_emc_yr_g  !<
    real, dimension(nlat) :: lucltrin_yr_g !<
    real, dimension(nlat) :: lucsocin_yr_g !<
    real, dimension(nlat) :: luc_emcn_yr_g  !<
    real, dimension(nlat) :: lucltrinn_yr_g !<
    real, dimension(nlat) :: lucsocinn_yr_g !<
    real, dimension(nlat) :: burnfrac_yr_g !<
    real, dimension(nlat) :: timharvarea_yr_g !<
    real, dimension(nlat) :: tileAge_yr_g !<
    real, dimension(nlat) :: bterm_yr_g    !<
    real, dimension(nlat) :: lterm_yr_g    !<
    real, dimension(nlat) :: mterm_yr_g    !<
    real, dimension(nlat) :: ch4WetSpec_yr_g  !<
    real, dimension(nlat) :: wetfdyn_yr_g  !<
    real, dimension(nlat) :: ch4WetDyn_yr_g  !<
    real, dimension(nlat) :: ch4soills_yr_g !<
    real, dimension(nlat) :: veghght_yr_g  !<
    real, dimension(nlat) :: peatdep_yr_g  !<
    real, dimension(nlat) :: peatSoilC_yr_g  !<
    real, dimension(nlat) :: cProduct_yr_g          !< Carbon in the LUC product pools (litter and soil C iccp2 position) \f$[kg C m^{-2}]\f$
    real, dimension(nlat) :: nProduct_yr_g          !< Nitrogen in the LUC product pools (litter and soil N iccp2 position) \f$[g N m^{-2}]\f$
    real, dimension(nlat) :: fProductDecomp_yr_g    !< Respiration of carbon from the LUC product pools (litter and soil C iccp2 position) \f$[kg C m^{-2} s^{-1}]\f$

    ! allocated with nlat, ignd:
    real, dimension(nlat,ignd) :: litrmass_yr_g !<
    real, dimension(nlat,ignd) :: soilcmas_yr_g !<
    real, dimension(nlat,ignd) :: tracerLitrMass_yr_g !<
    real, dimension(nlat,ignd) :: tracerSoilCMass_yr_g !<
    real, dimension(nlat,ignd) :: litres_yr_g   !<
    real, dimension(nlat,ignd) :: soilcres_yr_g !<
    real, dimension(nlat) :: bnf_tot_yr_g  !<
    real, dimension(nlat) :: bnf_s_Cveg_yr_g  !<
    real, dimension(nlat) :: bnf_free_yr_g  !<
    real, dimension(nlat) :: bnf_ant_yr_g  !<
    real, dimension(nlat) :: bnf_nat_yr_g  !<
    real, dimension(nlat) :: nstress_yr_g
    real, dimension(nlat) :: nitrif_yr_g      !<
    real, dimension(nlat) :: no_nit_yr_g      !<
    real, dimension(nlat) :: no_denit_yr_g    !<
    real, dimension(nlat) :: no_nitdenit_yr_g !<
    real, dimension(nlat) :: n2o_nit_yr_g     !<
    real, dimension(nlat) :: n2o_denit_yr_g   !<
    real, dimension(nlat) :: n2o_nitdenit_yr_g!<
    real, dimension(nlat) :: n2_denit_yr_g    !<
    real, dimension(nlat) :: nvol_yr_g        !<
    real, dimension(nlat) :: nleach_yr_g      !<
    real, dimension(nlat) :: appl_fert_yr_g   !<
    real, dimension(nlat) :: ndep_nh4_yr_g    !<
    real, dimension(nlat) :: ndep_no3_yr_g    !<
    real, dimension(nlat) :: ndemand_wp_npp_yr_g     !<
    real, dimension(nlat) :: nuptake_p_nh4_yr_g      !<
    real, dimension(nlat) :: nuptake_p_no3_yr_g      !<
    real, dimension(nlat) :: nuptake_a_actl_nh4_yr_g !<
    real, dimension(nlat) :: nuptake_a_actl_no3_yr_g !<
    real, dimension(nlat) :: nuptake_yr_g !<
    real, dimension(nlat) :: nleafns2s_yr_g     !<
    real, dimension(nlat) :: nstemns2s_yr_g     !<
    real, dimension(nlat) :: nrootns2s_yr_g     !<
    real, dimension(nlat) :: nalloc_l_yr_g      !<
    real, dimension(nlat) :: nalloc_s_yr_g      !<
    real, dimension(nlat) :: nalloc_r_yr_g      !<
    real, dimension(nlat) :: nresorped_s_yr_g   !<
    real, dimension(nlat) :: nresorped_r_yr_g   !<
    real, dimension(nlat) :: nre_alloc_s2l_yr_g !<
    real, dimension(nlat) :: nre_alloc_r2l_yr_g !<
    real, dimension(nlat) :: nlitr_l_yr_g       !<
    real, dimension(nlat) :: nlitr_s_yr_g       !<
    real, dimension(nlat) :: nlitr_r_yr_g       !<
    real, dimension(nlat) :: nlitr_yr_g         !<
    real, dimension(nlat) :: gl2bl_grass_nflux_yr_g !<
    real, dimension(nlat) :: c2n_l_yr_g         !<
    real, dimension(nlat) :: c2n_s_yr_g         !<
    real, dimension(nlat) :: c2n_r_yr_g         !<
    real, dimension(nlat) :: c2n_wp_yr_g        !<
    real, dimension(nlat) :: c2n_litr_yr_g      !<
    real, dimension(nlat) :: c2n_humus_yr_g     !<
    real, dimension(nlat) :: nhumtrs_yr_g       !<
    real, dimension(nlat) :: nmineral_litr_yr_g !<
    real, dimension(nlat) :: nmineral_humus_yr_g!<
    real, dimension(nlat) :: nimmobil_nh4_yr_g  !<
    real, dimension(nlat) :: nimmobil_no3_yr_g  !<
    real, dimension(nlat) :: netnmineral_yr_g!<
    real, dimension(nlat) :: fNnetland_yr_g     !<

  end type ctem_gridavg_annual

  type (ctem_gridavg_annual), save, target :: ctem_grd_yr

  !=================================================================================
  !> CTEM's variables per tile annual values
  type ctem_tileavg_annual

    ! c      Annual output for CTEM mosaic variables:
    ! c      (denoted by name ending in "_yr_m")
    !
    ! allocated with nlat, nmos:
    real, dimension(nlat,nmos) :: laimaxg_yr_t  !<
    real, dimension(nlat,nmos) :: gleafmas_yr_t   !<
    real, dimension(nlat,nmos) :: gleafmas_NS_yr_t !<
    real, dimension(nlat,nmos) :: gleafmass_yr_t  !<
    real, dimension(nlat,nmos) :: bleafmas_yr_t   !<
    real, dimension(nlat,nmos) :: stemmass_yr_t !<
    real, dimension(nlat,nmos) :: stemmass_NS_yr_t !<
    real, dimension(nlat,nmos) :: stemmasss_yr_t  !<
    real, dimension(nlat,nmos) :: rootmass_yr_t !<
    real, dimension(nlat,nmos) :: rootmass_NS_yr_t !<
    real, dimension(nlat,nmos) :: rootmasss_yr_t  !<
    real, dimension(nlat,nmos) :: tracerGLeafMass_yr_t    !<
    real, dimension(nlat,nmos) :: tracerStemMass_yr_t    !<
    real, dimension(nlat,nmos) :: tracerRootMass_yr_t    !<
    real, dimension(nlat,nmos) :: npp_yr_t      !<
    real, dimension(nlat,nmos) :: gpp_yr_t      !<
    real, dimension(nlat,nmos) :: vcmax0_yr_t     !<
    real, dimension(nlat,nmos) :: leafns2s_yr_t      !<
    real, dimension(nlat,nmos) :: stemns2s_yr_t      !<
    real, dimension(nlat,nmos) :: rootns2s_yr_t      !<
    real, dimension(nlat,nmos) :: re_alloc_s2l_yr_t  !<
    real, dimension(nlat,nmos) :: re_alloc_r2l_yr_t  !<
    real, dimension(nlat,nmos) :: re_alloc_sr2l_yr_t !<
    real, dimension(nlat,nmos) :: vgbiomas_yr_t !<
    real, dimension(nlat,nmos) :: autores_yr_t  !<
    real, dimension(nlat,nmos) :: rmrveg_yr_t  !<
    real, dimension(nlat,nmos) :: totcmass_yr_t !<
    real, dimension(nlat,nmos) :: nh4_mass_yr_t    !<
    real, dimension(nlat,nmos) :: no3_mass_yr_t    !<
    real, dimension(nlat,nmos) :: ngleafmas_yr_t   !<
    real, dimension(nlat,nmos) :: ngleafmas_NS_yr_t !<
    real, dimension(nlat,nmos) :: ngleafmass_yr_t  !<
    real, dimension(nlat,nmos) :: nbleafmas_yr_t   !<
    real, dimension(nlat,nmos) :: nstemmass_yr_t   !<
    real, dimension(nlat,nmos) :: nstemmass_NS_yr_t !<
    real, dimension(nlat,nmos) :: nstemmasss_yr_t  !<
    real, dimension(nlat,nmos) :: nrootmass_yr_t   !<
    real, dimension(nlat,nmos) :: nrootmass_NS_yr_t !<
    real, dimension(nlat,nmos) :: nrootmasss_yr_t  !<
    real, dimension(nlat,nmos) :: nlitrmass_yr_t   !<
    real, dimension(nlat,nmos) :: soilnmas_yr_t    !<
    real, dimension(nlat,nmos) :: nvgbiomas_yr_t   !<
    real, dimension(nlat,nmos) :: nep_yr_t      !<
    real, dimension(nlat,nmos) :: nepCMIP_yr_t      !<
    real, dimension(nlat,nmos) :: litrfall_yr_t   !<
    real, dimension(nlat,nmos) :: hetrores_yr_t !<
    real, dimension(nlat,nmos) :: nbp_yr_t      !<
    real, dimension(nlat,nmos) :: emit_co2_yr_t !<
    real, dimension(nlat,nmos) :: emit_co_yr_t  !<
    real, dimension(nlat,nmos) :: emit_ch4_yr_t !<
    real, dimension(nlat,nmos) :: emit_nmhc_yr_t !<
    real, dimension(nlat,nmos) :: emit_h2_yr_t  !<
    real, dimension(nlat,nmos) :: emit_nox_yr_t !<
    real, dimension(nlat,nmos) :: emit_n2o_yr_t !<
    real, dimension(nlat,nmos) :: emit_nh3_yr_t !<
    real, dimension(nlat,nmos) :: emit_pm25_yr_t !<
    real, dimension(nlat,nmos) :: emit_tpm_yr_t !<
    real, dimension(nlat,nmos) :: emit_tc_yr_t  !<
    real, dimension(nlat,nmos) :: emit_bc_yr_t  !<
    real, dimension(nlat,nmos) :: emit_oc_yr_t  !<
    real, dimension(nlat,nmos) :: emit_so2_yr_t  !<
    real, dimension(nlat,nmos) :: burnfrac_yr_t !<
    real, dimension(nlat,nmos) :: timharvarea_yr_t !<
    real, dimension(nlat,nmos) :: tileAge_yr_t !<
    real, dimension(nlat,nmos) :: smfuncveg_yr_t !<
    real, dimension(nlat,nmos) :: drgtstrs_yr_t !<
    real, dimension(nlat,ignd) :: betadrgt_yr_l !<
    real, dimension(nlat,nmos) :: bterm_yr_t    !<
    real, dimension(nlat,nmos) :: luc_emc_yr_t  !<
    real, dimension(nlat,nmos) :: lterm_yr_t    !<
    real, dimension(nlat,nmos) :: lucsocin_yr_t !<
    real, dimension(nlat,nmos) :: mterm_yr_t    !<
    real, dimension(nlat,nmos) :: lucltrin_yr_t !<
    real, dimension(nlat,nmos) :: luc_emcn_yr_t  !<
    real, dimension(nlat,nmos) :: lucltrinn_yr_t !<
    real, dimension(nlat,nmos) :: lucsocinn_yr_t !<
    real, dimension(nlat,nmos) :: ch4WetSpec_yr_t  !<
    real, dimension(nlat,nmos) :: wetfdyn_yr_t  !<
    real, dimension(nlat,nmos) :: ch4WetDyn_yr_t  !<
    real, dimension(nlat,nmos) :: ch4soills_yr_t !<
    real, dimension(nlat,nmos) :: veghght_yr_t  !<
    real, dimension(nlat,nmos) :: peatdep_yr_t  !<
    real, dimension(nlat,nmos) :: peatSoilC_yr_t  !<
    real, dimension(nlat,nmos) :: fProductDecomp_yr_t    !< Respiration of carbon from the LUC product pools (litter and soil C iccp2 position) \f$[kg C m^{-2} s^{-1}]\f$

    ! allocated with nlat, nmos, ignd:
    real, dimension(nlat,nmos,ignd) :: litrmass_yr_t !<
    real, dimension(nlat,nmos,ignd) :: soilcmas_yr_t !<
    real, dimension(nlat,nmos,ignd) :: litres_yr_t   !<
    real, dimension(nlat,nmos,ignd) :: soilcres_yr_t !<
    real, dimension(nlat,nmos,ignd) :: tracerLitrMass_yr_t !<
    real, dimension(nlat,nmos,ignd) :: tracerSoilCMass_yr_t !<
    real, dimension(nlat,nmos) :: bnf_tot_yr_t  !<
    real, dimension(nlat,nmos) :: bnf_free_yr_t  !<
    real, dimension(nlat,nmos) :: bnf_ant_yr_t  !<
    real, dimension(nlat,nmos) :: bnf_nat_yr_t  !<
    real, dimension(nlat,nmos) :: nstress_yr_t
    real, dimension(nlat,nmos) :: nitrif_yr_t      !<
    real, dimension(nlat,nmos) :: no_nit_yr_t      !<
    real, dimension(nlat,nmos) :: no_denit_yr_t    !<
    real, dimension(nlat,nmos) :: no_nitdenit_yr_t !<
    real, dimension(nlat,nmos) :: n2o_nit_yr_t     !<
    real, dimension(nlat,nmos) :: n2o_denit_yr_t   !<
    real, dimension(nlat,nmos) :: n2o_nitdenit_yr_t!<
    real, dimension(nlat,nmos) :: n2_denit_yr_t    !<
    real, dimension(nlat,nmos) :: nvol_yr_t        !<
    real, dimension(nlat,nmos) :: nleach_yr_t      !<
    real, dimension(nlat,nmos) :: appl_fert_yr_t   !<
    real, dimension(nlat,nmos) :: ndep_nh4_yr_t    !<
    real, dimension(nlat,nmos) :: ndep_no3_yr_t    !<
    real, dimension(nlat,nmos) :: ndemand_wp_npp_yr_t     !<
    real, dimension(nlat,nmos) :: nuptake_p_nh4_yr_t      !<
    real, dimension(nlat,nmos) :: nuptake_p_no3_yr_t      !<
    real, dimension(nlat,nmos) :: nuptake_a_actl_nh4_yr_t !<
    real, dimension(nlat,nmos) :: nuptake_a_actl_no3_yr_t !<
    real, dimension(nlat,nmos) :: nuptake_yr_t            !<
    real, dimension(nlat,nmos) :: nleafns2s_yr_t     !<
    real, dimension(nlat,nmos) :: nstemns2s_yr_t     !<
    real, dimension(nlat,nmos) :: nrootns2s_yr_t     !<
    real, dimension(nlat,nmos) :: nalloc_l_yr_t      !<
    real, dimension(nlat,nmos) :: nalloc_s_yr_t      !<
    real, dimension(nlat,nmos) :: nalloc_r_yr_t      !<
    real, dimension(nlat,nmos) :: nresorped_s_yr_t   !<
    real, dimension(nlat,nmos) :: nresorped_r_yr_t   !<
    real, dimension(nlat,nmos) :: nre_alloc_s2l_yr_t !<
    real, dimension(nlat,nmos) :: nre_alloc_r2l_yr_t !<
    real, dimension(nlat,nmos) :: nlitr_l_yr_t       !<
    real, dimension(nlat,nmos) :: nlitr_s_yr_t       !<
    real, dimension(nlat,nmos) :: nlitr_r_yr_t       !<
    real, dimension(nlat,nmos) :: nlitr_yr_t         !<
    real, dimension(nlat,nmos) :: gl2bl_grass_nflux_yr_t !<
    real, dimension(nlat,nmos) :: c2n_l_yr_t         !<
    real, dimension(nlat,nmos) :: c2n_s_yr_t         !<
    real, dimension(nlat,nmos) :: c2n_r_yr_t         !<
    real, dimension(nlat,nmos) :: c2n_wp_yr_t        !<
    real, dimension(nlat,nmos) :: c2n_litr_yr_t      !<
    real, dimension(nlat,nmos) :: c2n_humus_yr_t     !<
    real, dimension(nlat,nmos) :: nhumtrs_yr_t       !<
    real, dimension(nlat,nmos) :: nmineral_litr_yr_t !<
    real, dimension(nlat,nmos) :: nmineral_humus_yr_t!<
    real, dimension(nlat,nmos) :: nimmobil_nh4_yr_t  !<
    real, dimension(nlat,nmos) :: nimmobil_no3_yr_t  !<
    real, dimension(nlat,nmos) :: netnmineral_yr_t   !<
    real, dimension(nlat,nmos) :: fNnetland_yr_t     !<

  end type ctem_tileavg_annual

  type (ctem_tileavg_annual), save, target :: ctem_tile_yr

contains

  !==================================================

  !> \ingroup ctemOutputVars_resetMonthEnd
  !! @{
  !> Resets monthly variables at month end in preparation for next month
  subroutine resetMonthEnd (nltest, nmtest)

    use classicParams,    only : iccp2, icc, iccp1, ignd

    implicit none

    integer, intent(in) :: nltest
    integer, intent(in) :: nmtest

    integer :: i, m, j, k

    ! These are assigned to mid-month, but are not accumulated so can be
    ! zeroed out at the same time as the other month-end vars.
    do i = 1,nltest
      ctem_grd_mo%betadrgt_mo_g(i) = 0.0 
      ctem_tile_mo%betadrgt_mo_l(i,:) = 0.0
      ctem_mo%betadrgt_mo(i,:,:) = 0.0 

      ctem_grd_mo%SRHrow_mo_g(i) = 0.0 
      ctem_grd_mo%isirow_mo_g(i) = 0.0 
      ctem_grd_mo%buirow_mo_g(i) = 0.0 
      ctem_grd_mo%fwirow_mo_g(i) = 0.0 
      ctem_grd_mo%ffmcrow_mo_g(i) = 0.0 
      ctem_grd_mo%dmcrow_mo_g(i) = 0.0 
      ctem_grd_mo%dcrow_mo_g(i) = 0.0 

      ctem_mo%SRHrow_mo(i,:) = 0.0 
      ctem_mo%isirow_mo(i,:) = 0.0 
      ctem_mo%buirow_mo(i,:) = 0.0 
      ctem_mo%fwirow_mo(i,:) = 0.0 
      ctem_mo%ffmcrow_mo(i,:) = 0.0 
      ctem_mo%dmcrow_mo(i,:) = 0.0 
      ctem_mo%dcrow_mo(i,:) = 0.0 

      ctem_grd_mo%gleafmas_mo_g(i)  = 0.0
      ctem_grd_mo%bleafmas_mo_g(i)  = 0.0
      ctem_grd_mo%gleafmas_NS_mo_g(i) = 0.0
      ctem_grd_mo%gleafmass_mo_g(i) = 0.0
      ctem_grd_mo%stemmass_mo_g(i) = 0.0
      ctem_grd_mo%stemmass_NS_mo_g(i) = 0.0
      ctem_grd_mo%stemmasss_mo_g(i) = 0.0
      ctem_grd_mo%rootmass_mo_g(i) = 0.0
      ctem_grd_mo%rootmass_NS_mo_g(i) = 0.0
      ctem_grd_mo%rootmasss_mo_g(i) = 0.0
      ctem_grd_mo%litrmass_mo_g(i,1:ignd)=0.0
      ctem_grd_mo%soilcmas_mo_g(i,1:ignd)=0.0

      ctem_grd_mo%tracerStemMass_mo_g(i) = 0.0   
      ctem_grd_mo%tracerGLeafMass_mo_g(i) = 0.0  
      ctem_grd_mo% tracerRootMass_mo_g(i) = 0.0  
      ctem_grd_mo%tracerLitrMass_mo_g(i,1:ignd)=0.0   
      ctem_grd_mo%tracerSoilCMass_mo_g(i,1:ignd)=0.0 

      ctem_grd_mo%vgbiomas_mo_g(i) = 0.0
      ctem_grd_mo%totcmass_mo_g(i) = 0.0
      ctem_grd_mo%nh4_mass_mo_g(i) = 0.0
      ctem_grd_mo%no3_mass_mo_g(i) = 0.0
      ctem_grd_mo%ngleafmas_mo_g(i) = 0.0
      ctem_grd_mo%ngleafmas_NS_mo_g(i) = 0.0
      ctem_grd_mo%ngleafmass_mo_g(i) = 0.0
      ctem_grd_mo%nbleafmas_mo_g(i) = 0.0
      ctem_grd_mo%nstemmass_mo_g(i) = 0.0
      ctem_grd_mo%nstemmass_NS_mo_g(i) = 0.0
      ctem_grd_mo%nstemmasss_mo_g(i) = 0.0
      ctem_grd_mo%nrootmass_mo_g(i) = 0.0
      ctem_grd_mo%nrootmass_NS_mo_g(i) = 0.0
      ctem_grd_mo%nrootmasss_mo_g(i) = 0.0
      ctem_grd_mo%nvgbiomas_mo_g(i) = 0.0
      ctem_grd_mo%ndemand_wp_npp_mo_g(i) = 0.0
      ctem_grd_mo%c2n_l_mo_g(i) = 0.0
      ctem_grd_mo%c2n_s_mo_g(i) = 0.0
      ctem_grd_mo%c2n_r_mo_g(i) = 0.0
      ctem_grd_mo%c2n_wp_mo_g(i) = 0.0
      ctem_grd_mo%c2n_litr_mo_g(i) = 0.0
      ctem_grd_mo%c2n_humus_mo_g(i) = 0.0
      ctem_grd_mo%nlitrmass_mo_g(i) = 0.0
      ctem_grd_mo%soilnmas_mo_g(i) = 0.0
      do m = 1,nmtest
        ctem_tile_mo%gleafmas_mo_t(i,m)  = 0.0
        ctem_tile_mo%bleafmas_mo_t(i,m)  = 0.0
        ctem_tile_mo%gleafmas_NS_mo_t(i,m)= 0.0
        ctem_tile_mo%gleafmass_mo_t(i,m) = 0.0
        ctem_tile_mo%stemmass_mo_t(i,m) = 0.0
        ctem_tile_mo%stemmass_NS_mo_t(i,m) = 0.0
        ctem_tile_mo%stemmasss_mo_t(i,m) = 0.0
        ctem_tile_mo%rootmass_mo_t(i,m) = 0.0
        ctem_tile_mo%rootmass_NS_mo_t(i,m) = 0.0
        ctem_tile_mo%rootmasss_mo_t(i,m) = 0.0
        ctem_tile_mo%litrmass_mo_t(i,m,1:ignd)=0.0
        ctem_tile_mo%soilcmas_mo_t(i,m,1:ignd)=0.0
      
        ctem_tile_mo%tracerStemMass_mo_t(i,m) = 0.0
        ctem_tile_mo%tracerGLeafMass_mo_t(i,m) = 0.0
        ctem_tile_mo% tracerRootMass_mo_t(i,m) = 0.0
        ctem_tile_mo%tracerLitrMass_mo_t(i,m,1:ignd)=0.0
        ctem_tile_mo%tracerSoilCMass_mo_t(i,m,1:ignd)=0.0
      
        ctem_tile_mo%vgbiomas_mo_t(i,m) = 0.0
        ctem_tile_mo%totcmass_mo_t(i,m) = 0.0
        ctem_tile_mo%nh4_mass_mo_t(i,m) = 0.0
        ctem_tile_mo%no3_mass_mo_t(i,m) = 0.0
        ctem_tile_mo%ngleafmas_mo_t(i,m) = 0.0
        ctem_tile_mo%ngleafmas_NS_mo_t(i,m) = 0.0
        ctem_tile_mo%ngleafmass_mo_t(i,m) = 0.0
        ctem_tile_mo%nbleafmas_mo_t(i,m) = 0.0
        ctem_tile_mo%nstemmass_mo_t(i,m) = 0.0
        ctem_tile_mo%nstemmass_NS_mo_t(i,m) = 0.0
        ctem_tile_mo%nstemmasss_mo_t(i,m) = 0.0
        ctem_tile_mo%nrootmass_mo_t(i,m) = 0.0
        ctem_tile_mo%nrootmass_NS_mo_t(i,m) = 0.0
        ctem_tile_mo%nrootmasss_mo_t(i,m) = 0.0
        ctem_tile_mo%ndemand_wp_npp_mo_t(i,m) = 0.0
        ctem_tile_mo%c2n_l_mo_t(i,m) = 0.0
        ctem_tile_mo%c2n_s_mo_t(i,m) = 0.0
        ctem_tile_mo%c2n_r_mo_t(i,m) = 0.0
        ctem_tile_mo%c2n_wp_mo_t(i,m) = 0.0
        ctem_tile_mo%c2n_litr_mo_t(i,m) = 0.0
        ctem_tile_mo%c2n_humus_mo_t(i,m) = 0.0
        ctem_tile_mo%nlitrmass_mo_t(i,m) = 0.0
        ctem_tile_mo%soilnmas_mo_t(i,m) = 0.0
        ctem_tile_mo%nvgbiomas_mo_t(i,m) = 0.0
        do j = 1,icc
          ctem_mo%gleafmas_mo(i,m,j) = 0.0
          ctem_mo%bleafmas_mo(i,m,j) = 0.0
          ctem_mo%gleafmas_NS_mo(i,m,j) = 0.0
          ctem_mo%gleafmass_mo(i,m,j) = 0.0
          ctem_mo%stemmass_mo(i,m,j) = 0.0
          ctem_mo%stemmass_NS_mo(i,m,j) = 0.0
          ctem_mo%stemmasss_mo(i,m,j) = 0.0
          ctem_mo%rootmass_mo(i,m,j) = 0.0
          ctem_mo%rootmass_NS_mo(i,m,j) = 0.0
          ctem_mo%rootmasss_mo(i,m,j) = 0.0
          ctem_mo%rootdpth_mo(i,m,j) = 0.0
          ctem_mo%litrmass_mo(i,m,j,1:ignd)=0.0
          ctem_mo%soilcmas_mo(i,m,j,1:ignd)=0.0

          ctem_mo%tracerStemMass_mo(i,m,j) = 0.0
          ctem_mo%tracerGLeafMass_mo(i,m,j) = 0.0
          ctem_mo% tracerRootMass_mo(i,m,j) = 0.0
          ctem_mo%tracerLitrMass_mo(i,m,j,1:ignd)=0.0
          ctem_mo%tracerSoilCMass_mo(i,m,j,1:ignd)=0.0

          ctem_mo%vgbiomas_mo(i,m,j) = 0.0
          ctem_mo%totcmass_mo(i,m,j) = 0.0
          ctem_mo%nh4_mass_mo(i,m,j) = 0.0
          ctem_mo%no3_mass_mo(i,m,j) = 0.0
          ctem_mo%ngleafmas_mo(i,m,j) = 0.0
          ctem_mo%ngleafmas_NS_mo(i,m,j)= 0.0
          ctem_mo%ngleafmass_mo(i,m,j) = 0.0
          ctem_mo%nbleafmas_mo(i,m,j) = 0.0
          ctem_mo%nstemmass_mo(i,m,j) = 0.0
          ctem_mo%nstemmass_NS_mo(i,m,j)= 0.0
          ctem_mo%nstemmasss_mo(i,m,j) = 0.0
          ctem_mo%nrootmass_mo(i,m,j) = 0.0
          ctem_mo%nrootmass_NS_mo(i,m,j)= 0.0
          ctem_mo%nrootmasss_mo(i,m,j) = 0.0
          ctem_mo%ndemand_wp_npp_mo(i,m,j) = 0.0
          ctem_mo%c2n_l_mo(i,m,j) = 0.0
          ctem_mo%c2n_s_mo(i,m,j) = 0.0
          ctem_mo%c2n_r_mo(i,m,j) = 0.0
          ctem_mo%c2n_wp_mo(i,m,j) = 0.0
          ctem_mo%c2n_litr_mo(i,m,j) = 0.0
          ctem_mo%c2n_humus_mo(i,m,j) = 0.0
          ctem_mo%nlitrmass_mo(i,m,j) = 0.0
          ctem_mo%soilnmas_mo(i,m,j) = 0.0
          ctem_mo%nvgbiomas_mo(i,m,j) = 0.0
        end do
        ctem_mo%totcmass_mo(i,m,iccp1) = 0.0
        ctem_mo%litrmass_mo(i,m,iccp1,1:ignd)=0.0
        ctem_mo%soilcmas_mo(i,m,iccp1,1:ignd)=0.0
        ctem_mo%litrmass_mo(i,m,iccp2,1:ignd)=0.0
        ctem_mo%soilcmas_mo(i,m,iccp2,1:ignd)=0.0
        ctem_mo%tracerLitrMass_mo(i,m,iccp1,1:ignd)=0.0
        ctem_mo%tracerSoilCMass_mo(i,m,iccp1,1:ignd)=0.0  
        ctem_mo%tracerLitrMass_mo(i,m,iccp2,1:ignd)=0.0
        ctem_mo%tracerSoilCMass_mo(i,m,iccp2,1:ignd)=0.0              
        ctem_mo%nh4_mass_mo(i,m,iccp1) = 0.0
        ctem_mo%no3_mass_mo(i,m,iccp1) = 0.0
        ctem_mo%nlitrmass_mo(i,m,iccp1)= 0.0
        ctem_mo%soilnmas_mo(i,m,iccp1) = 0.0
        ctem_mo%nlitrmass_mo(i,m,iccp2)= 0.0
        ctem_mo%soilnmas_mo(i,m,iccp2) = 0.0
        ctem_mo%c2n_litr_mo(i,m,iccp1) = 0.0
        ctem_mo%c2n_humus_mo(i,m,iccp1)= 0.0
      end do
    end do

    ! Now zero out the month end vars.
    do i = 1,nltest
      ! Grid avg
      ctem_grd_mo%laimaxg_mo_g(i) = 0.0
      ctem_grd_mo%npp_mo_g(i) = 0.0
      ctem_grd_mo%gpp_mo_g(i) = 0.0
      ctem_grd_mo%vcmax0_mo_g(i) = 0.0
      ctem_grd_mo%leafns2s_mo_g(i) = 0.0
      ctem_grd_mo%stemns2s_mo_g(i) = 0.0
      ctem_grd_mo%rootns2s_mo_g(i) = 0.0
      ctem_grd_mo%re_alloc_s2l_mo_g(i) = 0.0
      ctem_grd_mo%re_alloc_r2l_mo_g(i) = 0.0
      ctem_grd_mo%re_alloc_sr2l_mo_g(i)= 0.0
      ctem_grd_mo%nep_mo_g(i) = 0.0
      ctem_grd_mo%nepCMIP_mo_g(i) = 0.0
      ctem_grd_mo%nbp_mo_g(i) = 0.0
      ctem_grd_mo%hetrores_mo_g(i) = 0.0
      ctem_grd_mo%autores_mo_g(i) = 0.0
      ctem_grd_mo%soilres_mo_g(i) = 0.0
      ctem_grd_mo%litres_mo_g(i,1:ignd)=0.0
      ctem_grd_mo%soilcres_mo_g(i,1:ignd)=0.0
      ctem_grd_mo%litrfall_mo_g(i) = 0.0
      ctem_grd_mo%humiftrs_mo_g(i) = 0.0
      ctem_grd_mo%tltrleaf_mo_g(i) = 0.0
      ctem_grd_mo%tltrstem_mo_g(i) = 0.0
      ctem_grd_mo%tltrroot_mo_g(i) = 0.0
      ctem_grd_mo%fFireCVeg_mo_g(i) = 0.0
      ctem_grd_mo%fFireLitter_mo_g(i) = 0.0
      ctem_grd_mo%fFireCSoil_mo_g(i) = 0.0
      ctem_grd_mo%emit_co2_mo_g(i) = 0.0
      ctem_grd_mo%emit_co_mo_g(i) = 0.0
      ctem_grd_mo%emit_ch4_mo_g(i) = 0.0
      ctem_grd_mo%emit_nmhc_mo_g(i) = 0.0
      ctem_grd_mo%emit_h2_mo_g(i) = 0.0
      ctem_grd_mo%emit_nox_mo_g(i) = 0.0
      ctem_grd_mo%emit_n2o_mo_g(i) = 0.0
      ctem_grd_mo%emit_nh3_mo_g(i) = 0.0
      ctem_grd_mo%emit_pm25_mo_g(i) = 0.0
      ctem_grd_mo%emit_tpm_mo_g(i) = 0.0
      ctem_grd_mo%emit_tc_mo_g(i) = 0.0
      ctem_grd_mo%emit_bc_mo_g(i) = 0.0
      ctem_grd_mo%emit_oc_mo_g(i) = 0.0
      ctem_grd_mo%emit_so2_mo_g(i) = 0.0
      ctem_grd_mo%smfuncveg_mo_g(i) = 0.0
      Ctem_grd_mo%drgtstrs_mo_g(i) = 0.0
      ctem_grd_mo%luc_emc_mo_g(i) = 0.0
      ctem_grd_mo%lucsocin_mo_g(i) = 0.0
      ctem_grd_mo%lucltrin_mo_g(i) = 0.0
      ctem_grd_mo%luc_emcn_mo_g(i) = 0.0
      ctem_grd_mo%lucsocinn_mo_g(i) = 0.0
      ctem_grd_mo%lucltrinn_mo_g(i) = 0.0
      ctem_grd_mo%burnfrac_mo_g(i) = 0.0
      ctem_grd_mo%timharvarea_mo_g(i) = 0.0  
      ctem_grd_mo%tileAge_mo_g(i) = 0.0   
      ctem_grd_mo%bterm_mo_g(i)    = 0.0
      ctem_grd_mo%lterm_mo_g(i)    = 0.0
      ctem_grd_mo%mterm_mo_g(i)    = 0.0
      ctem_grd_mo%ch4WetSpec_mo_g(i)  = 0.0
      ctem_grd_mo%wetfdyn_mo_g(i)  = 0.0
      ctem_grd_mo%wetfpres_mo_g(i)  = 0.0
      ctem_grd_mo%ch4WetDyn_mo_g(i)  = 0.0
      ctem_grd_mo%ch4soills_mo_g(i)  = 0.0
      ctem_grd_mo%cProduct_mo_g(i)  = 0.0
      ctem_grd_mo%nProduct_mo_g(i)  = 0.0
      ctem_grd_mo%fProductDecomp_mo_g(i)  = 0.0
      ctem_grd_mo%bnf_tot_mo_g(i) = 0.0
      ctem_grd_mo%bnf_free_mo_g(i) = 0.0
      ctem_grd_mo%bnf_ant_mo_g(i) = 0.0
      ctem_grd_mo%bnf_nat_mo_g(i) = 0.0
      ctem_grd_mo%nstress_mo_g(i) = 0.0
      ctem_grd_mo%nitrif_mo_g(i) = 0.0
      ctem_grd_mo%no_nit_mo_g(i) = 0.0
      ctem_grd_mo%no_denit_mo_g(i) = 0.0
      ctem_grd_mo%no_nitdenit_mo_g(i) = 0.0
      ctem_grd_mo%n2o_nit_mo_g(i) = 0.0
      ctem_grd_mo%n2o_denit_mo_g(i) = 0.0
      ctem_grd_mo%n2o_nitdenit_mo_g(i) = 0.0
      ctem_grd_mo%n2_denit_mo_g(i) = 0.0
      ctem_grd_mo%nvol_mo_g(i) = 0.0
      ctem_grd_mo%nleach_mo_g(i) = 0.0
      ctem_grd_mo%appl_fert_mo_g(i) = 0.0
      ctem_grd_mo%ndep_nh4_mo_g(i) = 0.0
      ctem_grd_mo%ndep_no3_mo_g(i) = 0.0
      ctem_grd_mo%nuptake_p_nh4_mo_g(i) = 0.0
      ctem_grd_mo%nuptake_p_no3_mo_g(i) = 0.0
      ctem_grd_mo%nuptake_a_actl_nh4_mo_g(i) = 0.0
      ctem_grd_mo%nuptake_a_actl_no3_mo_g(i) = 0.0
      ctem_grd_mo%nuptake_mo_g(i) = 0.0
      ctem_grd_mo%nalloc_l_mo_g(i) = 0.0
      ctem_grd_mo%nalloc_s_mo_g(i) = 0.0
      ctem_grd_mo%nalloc_r_mo_g(i) = 0.0
      ctem_grd_mo%nresorped_s_mo_g(i) = 0.0
      ctem_grd_mo%nresorped_r_mo_g(i) = 0.0
      ctem_grd_mo%nre_alloc_s2l_mo_g(i)= 0.0
      ctem_grd_mo%nre_alloc_r2l_mo_g(i)= 0.0
      ctem_grd_mo%nleafns2s_mo_g(i)  = 0.0
      ctem_grd_mo%nstemns2s_mo_g(i) = 0.0
      ctem_grd_mo%nrootns2s_mo_g(i) = 0.0
      ctem_grd_mo%nlitr_l_mo_g(i) = 0.0
      ctem_grd_mo%nlitr_s_mo_g(i) = 0.0
      ctem_grd_mo%nlitr_r_mo_g(i) = 0.0
      ctem_grd_mo%nlitr_mo_g(i) = 0.0
      ctem_grd_mo%gl2bl_grass_nflux_mo_g(i) = 0.0
      ! ctem_grd_mo%c2n_l_mo_g(i) = 0.0
      ! ctem_grd_mo%c2n_s_mo_g(i) = 0.0
      ! ctem_grd_mo%c2n_r_mo_g(i) = 0.0
      ! ctem_grd_mo%c2n_wp_mo_g(i) = 0.0
      ! ctem_grd_mo%c2n_litr_mo_g(i) = 0.0
      ! ctem_grd_mo%c2n_humus_mo_g(i) = 0.0
      ctem_grd_mo%nhumtrs_mo_g(i) = 0.0
      ctem_grd_mo%nmineral_litr_mo_g(i) = 0.0
      ctem_grd_mo%nmineral_humus_mo_g(i) = 0.0
      ctem_grd_mo%netnmineral_mo_g(i) = 0.0
      ctem_grd_mo%nimmobil_nh4_mo_g(i) = 0.0
      ctem_grd_mo%nimmobil_no3_mo_g(i) = 0.0
      ctem_grd_mo%fNnetland_mo_g(i) = 0.0

      do m = 1,nmtest
        ! Tile avg
        ctem_tile_mo%laimaxg_mo_t(i,m) = 0.0
        ctem_tile_mo%npp_mo_t(i,m) = 0.0
        ctem_tile_mo%gpp_mo_t(i,m) = 0.0
        ctem_tile_mo%vcmax0_mo_t(i,m) = 0.0
        ctem_tile_mo%leafns2s_mo_t(i,m) = 0.0
        ctem_tile_mo%stemns2s_mo_t(i,m) = 0.0
        ctem_tile_mo%rootns2s_mo_t(i,m) = 0.0
        ctem_tile_mo%re_alloc_s2l_mo_t(i,m) = 0.0
        ctem_tile_mo%re_alloc_r2l_mo_t(i,m) = 0.0
        ctem_tile_mo%re_alloc_sr2l_mo_t(i,m) = 0.0
        ctem_tile_mo%nep_mo_t(i,m) = 0.0
        ctem_tile_mo%nepCMIP_mo_t(i,m) = 0.0
        ctem_tile_mo%nbp_mo_t(i,m) = 0.0
        ctem_tile_mo%hetrores_mo_t(i,m) = 0.0
        ctem_tile_mo%autores_mo_t(i,m) = 0.0
        ctem_tile_mo%soilres_mo_t(i,m) = 0.0
        ctem_tile_mo%litres_mo_t(i,m,1:ignd)=0.0
        ctem_tile_mo%soilcres_mo_t(i,m,1:ignd)=0.0
        ctem_tile_mo%litrfall_mo_t(i,m) = 0.0
        ctem_tile_mo%humiftrs_mo_t(i,m) = 0.0
        ctem_tile_mo%tltrleaf_mo_t(i,m) = 0.0
        ctem_tile_mo%tltrstem_mo_t(i,m) = 0.0
        ctem_tile_mo%tltrroot_mo_t(i,m) = 0.0
        ctem_tile_mo%fFireCVeg_mo_t(i,m) = 0.0
        ctem_tile_mo%fFireLitter_mo_t(i,m) = 0.0
        ctem_tile_mo%fFireCSoil_mo_t(i,m) = 0.0
        ctem_tile_mo%emit_co2_mo_t(i,m) = 0.0
        ctem_tile_mo%emit_co_mo_t(i,m) = 0.0
        ctem_tile_mo%emit_ch4_mo_t(i,m) = 0.0
        ctem_tile_mo%emit_nmhc_mo_t(i,m) = 0.0
        ctem_tile_mo%emit_h2_mo_t(i,m) = 0.0
        ctem_tile_mo%emit_nox_mo_t(i,m) = 0.0
        ctem_tile_mo%emit_n2o_mo_t(i,m) = 0.0
        ctem_tile_mo%emit_nh3_mo_t(i,m) = 0.0
        ctem_tile_mo%emit_pm25_mo_t(i,m) = 0.0
        ctem_tile_mo%emit_tpm_mo_t(i,m) = 0.0
        ctem_tile_mo%emit_tc_mo_t(i,m) = 0.0
        ctem_tile_mo%emit_bc_mo_t(i,m) = 0.0
        ctem_tile_mo%emit_oc_mo_t(i,m) = 0.0
        ctem_tile_mo%emit_so2_mo_t(i,m) = 0.0
        ctem_tile_mo%smfuncveg_mo_t(i,m) = 0.0
        ctem_tile_mo%drgtstrs_mo_t(i,m) = 0.0
        ctem_tile_mo%luc_emc_mo_t(i,m) = 0.0
        ctem_tile_mo%lucsocin_mo_t(i,m) = 0.0
        ctem_tile_mo%lucltrin_mo_t(i,m) = 0.0
        ctem_tile_mo%luc_emcn_mo_t(i,m) = 0.0
        ctem_tile_mo%lucsocinn_mo_t(i,m) = 0.0
        ctem_tile_mo%lucltrinn_mo_t(i,m) = 0.0
        ctem_tile_mo%burnfrac_mo_t(i,m) = 0.0
        ctem_tile_mo%timharvarea_mo_t(i,m) = 0.0  
        ctem_tile_mo%tileAge_mo_t(i,m) = 0.0   
        ctem_tile_mo%bterm_mo_t(i,m)    = 0.0
        ctem_tile_mo%lterm_mo_t(i,m)    = 0.0
        ctem_tile_mo%mterm_mo_t(i,m)    = 0.0
        ctem_tile_mo%ch4WetSpec_mo_t(i,m)  = 0.0
        ctem_tile_mo%wetfdyn_mo_t(i,m)  = 0.0
        ctem_tile_mo%wetfpres_mo_t(i,m)  = 0.0
        ctem_tile_mo%ch4WetDyn_mo_t(i,m)  = 0.0
        ctem_tile_mo%ch4soills_mo_t(i,m)  = 0.0
        ctem_tile_mo%wind_mo_t(i,m) = 0.0
        ctem_tile_mo%fProductDecomp_mo_t(i,m) = 0.0
        ctem_tile_mo%bnf_tot_mo_t(i,m) = 0.0
        ctem_tile_mo%bnf_free_mo_t(i,m) = 0.0
        ctem_tile_mo%bnf_ant_mo_t(i,m) = 0.0
        ctem_tile_mo%bnf_nat_mo_t(i,m) = 0.0
        ctem_tile_mo%nstress_mo_t(i,m) = 0.0
        ctem_tile_mo%nitrif_mo_t(i,m) = 0.0
        ctem_tile_mo%no_nit_mo_t(i,m) = 0.0
        ctem_tile_mo%no_denit_mo_t(i,m) = 0.0
        ctem_tile_mo%no_nitdenit_mo_t(i,m) = 0.0
        ctem_tile_mo%n2o_nit_mo_t(i,m) = 0.0
        ctem_tile_mo%n2o_denit_mo_t(i,m) = 0.0
        ctem_tile_mo%n2o_nitdenit_mo_t(i,m) = 0.0
        ctem_tile_mo%n2_denit_mo_t(i,m) = 0.0
        ctem_tile_mo%nvol_mo_t(i,m) = 0.0
        ctem_tile_mo%nleach_mo_t(i,m) = 0.0
        ctem_tile_mo%appl_fert_mo_t(i,m) = 0.0
        ctem_tile_mo%ndep_nh4_mo_t(i,m) = 0.0
        ctem_tile_mo%ndep_no3_mo_t(i,m) = 0.0
        ctem_tile_mo%nuptake_p_nh4_mo_t(i,m) = 0.0
        ctem_tile_mo%nuptake_p_no3_mo_t(i,m) = 0.0
        ctem_tile_mo%nuptake_a_actl_nh4_mo_t(i,m) = 0.0
        ctem_tile_mo%nuptake_a_actl_no3_mo_t(i,m) = 0.0
        ctem_tile_mo%nuptake_mo_t(i,m) = 0.0
        ctem_tile_mo%nalloc_l_mo_t(i,m) = 0.0
        ctem_tile_mo%nalloc_s_mo_t(i,m) = 0.0
        ctem_tile_mo%nalloc_r_mo_t(i,m) = 0.0
        ctem_tile_mo%nresorped_s_mo_t(i,m) = 0.0
        ctem_tile_mo%nresorped_r_mo_t(i,m) = 0.0
        ctem_tile_mo%nre_alloc_s2l_mo_t(i,m) = 0.0
        ctem_tile_mo%nre_alloc_r2l_mo_t(i,m) = 0.0
        ctem_tile_mo%nleafns2s_mo_t(i,m) = 0.0
        ctem_tile_mo%nstemns2s_mo_t(i,m) = 0.0
        ctem_tile_mo%nrootns2s_mo_t(i,m) = 0.0
        ctem_tile_mo%nlitr_l_mo_t(i,m) = 0.0
        ctem_tile_mo%nlitr_s_mo_t(i,m) = 0.0
        ctem_tile_mo%nlitr_r_mo_t(i,m) = 0.0
        ctem_tile_mo%nlitr_mo_t(i,m) = 0.0
        ctem_tile_mo%gl2bl_grass_nflux_mo_t(i,m) = 0.0
        ctem_tile_mo%c2n_l_mo_t(i,m) = 0.0
        ctem_tile_mo%c2n_s_mo_t(i,m) = 0.0
        ctem_tile_mo%c2n_r_mo_t(i,m) = 0.0
        ctem_tile_mo%c2n_wp_mo_t(i,m) = 0.0
        ctem_tile_mo%c2n_litr_mo_t(i,m) = 0.0
        ctem_tile_mo%c2n_humus_mo_t(i,m) = 0.0
        ctem_tile_mo%nhumtrs_mo_t(i,m) = 0.0
        ctem_tile_mo%nmineral_litr_mo_t(i,m) = 0.0
        ctem_tile_mo%nmineral_humus_mo_t(i,m) = 0.0
        ctem_tile_mo%netnmineral_mo_t(i,m) = 0.0
        ctem_tile_mo%nimmobil_nh4_mo_t(i,m) = 0.0
        ctem_tile_mo%nimmobil_no3_mo_t(i,m) = 0.0
        ctem_tile_mo%fNnetland_mo_t(i,m) = 0.0
        ctem_mo%timharvarea_mo(i,m) = 0.0  
        ctem_mo%tileAge_mo(i,m) = 0.0   

        do j = 1,icc
          ! per pft
          ctem_mo%laimaxg_mo(i,m,j) = 0.0
          ctem_mo%cc_mo(i,m,j) = 0.0
          ctem_mo%mm_mo(i,m,j) = 0.0
          ctem_mo%npp_mo(i,m,j) = 0.0
          ctem_mo%gpp_mo(i,m,j) = 0.0
          ctem_mo%vcmax0_mo(i,m,j) = 0.0
          ctem_mo%leafns2s_mo(i,m,j) = 0.0
          ctem_mo%stemns2s_mo(i,m,j) = 0.0
          ctem_mo%rootns2s_mo(i,m,j) = 0.0
          ctem_mo%re_alloc_s2l_mo(i,m,j) = 0.0
          ctem_mo%re_alloc_r2l_mo(i,m,j) = 0.0
          ctem_mo%re_alloc_sr2l_mo(i,m,j) = 0.0
          ctem_mo%nep_mo(i,m,j) = 0.0
          ctem_mo%nepCMIP_mo(i,m,j) = 0.0
          ctem_mo%nbp_mo(i,m,j) = 0.0
          ctem_mo%hetrores_mo(i,m,j) = 0.0
          ctem_mo%autores_mo(i,m,j) = 0.0
          ctem_mo%soilres_mo(i,m,j) = 0.0
          ctem_mo%litres_mo(i,m,j,1:ignd)=0.0
          ctem_mo%soilcres_mo(i,m,j,1:ignd)=0.0
          ctem_mo%litrfallveg_mo(i,m,j) = 0.0
          ctem_mo%humiftrsveg_mo(i,m,j) = 0.0
          ctem_mo%tltrleaf_mo(i,m,j) = 0.0
          ctem_mo%tltrstem_mo(i,m,j) = 0.0
          ctem_mo%tltrroot_mo(i,m,j) = 0.0
          ctem_mo%fFireCVeg_mo(i,m,j) = 0.0
          ctem_mo%fFireLitter_mo(i,m,j) = 0.0
          ctem_mo%fFireCSoil_mo(i,m,j) = 0.0
          ctem_mo%emit_co2_mo(i,m,j) = 0.0
          ctem_mo%emit_co_mo(i,m,j) = 0.0
          ctem_mo%emit_ch4_mo(i,m,j) = 0.0
          ctem_mo%emit_nmhc_mo(i,m,j) = 0.0
          ctem_mo%emit_h2_mo(i,m,j) = 0.0
          ctem_mo%emit_nox_mo(i,m,j) = 0.0
          ctem_mo%emit_n2o_mo(i,m,j) = 0.0
          ctem_mo%emit_nh3_mo(i,m,j) = 0.0
          ctem_mo%emit_pm25_mo(i,m,j) = 0.0
          ctem_mo%emit_tpm_mo(i,m,j) = 0.0
          ctem_mo%emit_tc_mo(i,m,j) = 0.0
          ctem_mo%emit_bc_mo(i,m,j) = 0.0
          ctem_mo%emit_oc_mo(i,m,j) = 0.0
          ctem_mo%emit_so2_mo(i,m,j) = 0.0
          ctem_mo%burnfrac_mo(i,m,j) = 0.0
          ctem_mo%bterm_mo(i,m,j) = 0.0
          ctem_mo%mterm_mo(i,m,j) = 0.0
          ctem_mo%smfuncveg_mo(i,m,j) = 0.0
          ctem_mo%drgtstrs_mo(i,m,j) = 0.0
          ctem_mo%bnf_tot_mo(i,m,j) = 0.0
          ctem_mo%bnf_free_mo(i,m,j) = 0.0
          ctem_mo%bnf_ant_mo(i,m,j) = 0.0
          ctem_mo%bnf_nat_mo(i,m,j) = 0.0
          ctem_mo%nstress_mo(i,m,j) = 0.0
          ctem_mo%nitrif_mo(i,m,j) = 0.0
          ctem_mo%no_nit_mo(i,m,j) = 0.0
          ctem_mo%no_denit_mo(i,m,j) = 0.0
          ctem_mo%no_nitdenit_mo(i,m,j) = 0.0
          ctem_mo%n2o_nit_mo(i,m,j) = 0.0
          ctem_mo%n2o_denit_mo(i,m,j) = 0.0
          ctem_mo%n2o_nitdenit_mo(i,m,j) = 0.0
          ctem_mo%n2_denit_mo(i,m,j) = 0.0
          ctem_mo%nvol_mo(i,m,j) = 0.0
          ctem_mo%nleach_mo(i,m,j) = 0.0
          ctem_mo%appl_fert_mo(i,m,j) = 0.0
          ctem_mo%ndep_nh4_mo(i,m,j) = 0.0
          ctem_mo%ndep_no3_mo(i,m,j) = 0.0
          ctem_mo%nuptake_p_nh4_mo(i,m,j) = 0.0
          ctem_mo%nuptake_p_no3_mo(i,m,j) = 0.0
          ctem_mo%nuptake_a_actl_nh4_mo(i,m,j) = 0.0
          ctem_mo%nuptake_a_actl_no3_mo(i,m,j) = 0.0
          ctem_mo%nuptake_mo(i,m,j) = 0.0
          ctem_mo%nalloc_l_mo(i,m,j) = 0.0
          ctem_mo%nalloc_s_mo(i,m,j) = 0.0
          ctem_mo%nalloc_r_mo(i,m,j) = 0.0
          ctem_mo%nresorped_s_mo(i,m,j) = 0.0
          ctem_mo%nresorped_r_mo(i,m,j) = 0.0
          ctem_mo%nre_alloc_s2l_mo(i,m,j) = 0.0
          ctem_mo%nre_alloc_r2l_mo(i,m,j) = 0.0
          ctem_mo%nleafns2s_mo(i,m,j) = 0.0
          ctem_mo%nstemns2s_mo(i,m,j) = 0.0
          ctem_mo%nrootns2s_mo(i,m,j) = 0.0
          ctem_mo%nlitr_l_mo(i,m,j) = 0.0
          ctem_mo%nlitr_s_mo(i,m,j) = 0.0
          ctem_mo%nlitr_r_mo(i,m,j) = 0.0
          ctem_mo%nlitr_mo(i,m,j) = 0.0
          ctem_mo%gl2bl_grass_nflux_mo(i,m,j) = 0.0
          ctem_mo%c2n_l_mo(i,m,j) = 0.0
          ctem_mo%c2n_s_mo(i,m,j) = 0.0
          ctem_mo%c2n_r_mo(i,m,j) = 0.0
          ctem_mo%c2n_wp_mo(i,m,j) = 0.0
          ctem_mo%c2n_litr_mo(i,m,j) = 0.0
          ctem_mo%c2n_humus_mo(i,m,j) = 0.0
          ctem_mo%nhumtrs_mo(i,m,j) = 0.0
          ctem_mo%nmineral_litr_mo(i,m,j) = 0.0
          ctem_mo%nmineral_humus_mo(i,m,j) = 0.0
          ctem_mo%netnmineral_mo(i,m,j) = 0.0
          ctem_mo%nimmobil_nh4_mo(i,m,j) = 0.0
          ctem_mo%nimmobil_no3_mo(i,m,j) = 0.0
          ctem_mo%fNnetland_mo(i,m,j) = 0.0
        end do

        ctem_mo%nep_mo(i,m,iccp1) = 0.0
        ctem_mo%nepCMIP_mo(i,m,iccp1) = 0.0
        ctem_mo%nbp_mo(i,m,iccp1) = 0.0
        ctem_mo%hetrores_mo(i,m,iccp1) = 0.0
        ctem_mo%humiftrsveg_mo(i,m,iccp1) = 0.0
        ctem_mo%humiftrsveg_mo(i,m,iccp2) = 0.0


        ctem_mo%bnf_tot_mo(i,m,iccp1) = 0.0
        ctem_mo%bnf_free_mo(i,m,iccp1) = 0.0
        ctem_mo%nitrif_mo(i,m,iccp1) = 0.0
        ctem_mo%no_nit_mo(i,m,iccp1) = 0.0
        ctem_mo%no_denit_mo(i,m,iccp1) = 0.0
        ctem_mo%no_nitdenit_mo(i,m,iccp1) = 0.0
        ctem_mo%n2o_nit_mo(i,m,iccp1) = 0.0
        ctem_mo%n2o_denit_mo(i,m,iccp1) = 0.0
        ctem_mo%n2o_nitdenit_mo(i,m,iccp1) = 0.0
        ctem_mo%n2_denit_mo(i,m,iccp1) = 0.0
        ctem_mo%nvol_mo(i,m,iccp1) = 0.0
        ctem_mo%nleach_mo(i,m,iccp1) = 0.0
        ctem_mo%appl_fert_mo(i,m,iccp1) = 0.0
        ctem_mo%ndep_nh4_mo(i,m,iccp1) = 0.0
        ctem_mo%ndep_no3_mo(i,m,iccp1) = 0.0
        ctem_mo%c2n_litr_mo(i,m,iccp1) = 0.0
        ctem_mo%c2n_humus_mo(i,m,iccp1) = 0.0
        ctem_mo%nhumtrs_mo(i,m,iccp1) = 0.0
        ctem_mo%nmineral_litr_mo(i,m,iccp1) = 0.0
        ctem_mo%nmineral_humus_mo(i,m,iccp1) = 0.0
        ctem_mo%netnmineral_mo(i,m,iccp1) = 0.0
        ctem_mo%nimmobil_nh4_mo(i,m,iccp1) = 0.0
        ctem_mo%nimmobil_no3_mo(i,m,iccp1) = 0.0
        ctem_mo%fNnetland_mo(i,m,iccp1) = 0.0

        ctem_mo%litres_mo(i,m,iccp1,1:ignd)=0.0
        ctem_mo%soilcres_mo(i,m,iccp1,1:ignd)=0.0
        ctem_mo%humiftrsveg_mo(i,m,iccp1)=0.0
        
        ctem_mo%litres_mo(i,m,iccp2,1:ignd)=0.0
        ctem_mo%soilcres_mo(i,m,iccp2,1:ignd)=0.0
        ctem_mo%humiftrsveg_mo(i,m,iccp2)=0.0

      end do ! nmtest

    end do ! nltest

  end subroutine resetMonthEnd
  !! @}
  !==================================================

  !> \ingroup ctemOutputVars_resetYearEnd
  !! @{
  !> Resets annual variables in preparation for next year
  subroutine resetYearEnd (nltest, nmtest)

    use classicParams,   only : iccp2, icc, iccp1, ignd

    implicit none

    integer, intent(in) :: nltest
    integer, intent(in) :: nmtest

    integer :: i, m, j, K

    do i = 1,nltest
      ! Grid avg
      ctem_grd_yr%betadrgt_yr_g(i) = 0.0
      ctem_yr%betadrgt_yr(i,:,:) = 0.0
      ctem_tile_yr%betadrgt_yr_l(i,:) = 0.0

      ctem_grd_yr%SRHrow_yr_g(i) = 0.0 
      ctem_grd_yr%isirow_yr_g(i) = 0.0 
      ctem_grd_yr%buirow_yr_g(i) = 0.0 
      ctem_grd_yr%fwirow_yr_g(i) = 0.0 
      ctem_grd_yr%ffmcrow_yr_g(i) = 0.0 
      ctem_grd_yr%dmcrow_yr_g(i) = 0.0 
      ctem_grd_yr%dcrow_yr_g(i) = 0.0 

      ctem_yr%SRHrow_yr(i,:) = 0.0 
      ctem_yr%isirow_yr(i,:) = 0.0 
      ctem_yr%buirow_yr(i,:) = 0.0 
      ctem_yr%fwirow_yr(i,:) = 0.0 
      ctem_yr%ffmcrow_yr(i,:) = 0.0 
      ctem_yr%dmcrow_yr(i,:) = 0.0 
      ctem_yr%dcrow_yr(i,:) = 0.0

      ctem_grd_yr%laimaxg_yr_g(i) = 0.0
      ctem_grd_yr%gleafmas_yr_g(i) = 0.0
      ctem_grd_yr%gleafmas_NS_yr_g(i) = 0.0
      ctem_grd_yr%gleafmass_yr_g(i) = 0.0
      ctem_grd_yr%bleafmas_yr_g(i) = 0.0
      ctem_grd_yr%stemmass_yr_g(i) = 0.0
      ctem_grd_yr%stemmass_NS_yr_g(i) = 0.0
      ctem_grd_yr%stemmasss_yr_g(i) = 0.0
      ctem_grd_yr%rootmass_yr_g(i) = 0.0
      ctem_grd_yr%rootmass_NS_yr_g(i) = 0.0
      ctem_grd_yr%rootmasss_yr_g(i) = 0.0
      ctem_grd_yr%tracerGLeafMass_yr_g(i) = 0.0
      ctem_grd_yr%tracerStemMass_yr_g(i) = 0.0
      ctem_grd_yr%tracerRootMass_yr_g(i) = 0.0
      ctem_grd_yr%litrmass_yr_g(i,1:ignd)=0.0
      ctem_grd_yr%soilcmas_yr_g(i,1:ignd)=0.0
      ctem_grd_yr%litres_yr_g(i,1:ignd)=0.0
      ctem_grd_yr%soilcres_yr_g(i,1:ignd)=0.0
      ctem_grd_yr%tracerLitrMass_yr_g(i,1:ignd)=0.0
      ctem_grd_yr%tracerSoilCMass_yr_g(i,1:ignd)=0.0
      ctem_grd_yr%nh4_mass_yr_g(i) = 0.0
      ctem_grd_yr%no3_mass_yr_g(i) = 0.0
      ctem_grd_yr%ngleafmas_yr_g(i) = 0.0
      ctem_grd_yr%ngleafmas_NS_yr_g(i) = 0.0
      ctem_grd_yr%ngleafmass_yr_g(i) = 0.0
      ctem_grd_yr%nbleafmas_yr_g(i) = 0.0
      ctem_grd_yr%nstemmass_yr_g(i) = 0.0
      ctem_grd_yr%nstemmass_NS_yr_g(i) = 0.0
      ctem_grd_yr%nstemmasss_yr_g(i) = 0.0
      ctem_grd_yr%nrootmass_yr_g(i) = 0.0
      ctem_grd_yr%nrootmass_NS_yr_g(i) = 0.0
      ctem_grd_yr%nrootmasss_yr_g(i) = 0.0
      ctem_grd_yr%nvgbiomas_yr_g(i) = 0.0
      ctem_grd_yr%ndemand_wp_npp_yr_g(i) = 0.0
      ctem_grd_yr%c2n_l_yr_g(i) = 0.0
      ctem_grd_yr%c2n_s_yr_g(i) = 0.0
      ctem_grd_yr%c2n_r_yr_g(i) = 0.0
      ctem_grd_yr%c2n_wp_yr_g(i) = 0.0
      ctem_grd_yr%c2n_litr_yr_g(i) = 0.0
      ctem_grd_yr%c2n_humus_yr_g(i) = 0.0
      ctem_grd_yr%nlitrmass_yr_g(i) = 0.0
      ctem_grd_yr%soilnmas_yr_g(i) = 0.0
      ctem_grd_yr%vgbiomas_yr_g(i) = 0.0
      ctem_grd_yr%totcmass_yr_g(i) = 0.0
      ctem_grd_yr%veghght_yr_g(i) = 0.0
      ctem_grd_yr%npp_yr_g(i) = 0.0
      ctem_grd_yr%gpp_yr_g(i) = 0.0
      ctem_grd_yr%vcmax0_yr_g(i) = 0.0
      ctem_grd_yr%leafns2s_yr_g(i) = 0.0
      ctem_grd_yr%stemns2s_yr_g(i) = 0.0
      ctem_grd_yr%rootns2s_yr_g(i) = 0.0
      ctem_grd_yr%re_alloc_s2l_yr_g(i) = 0.0
      ctem_grd_yr%re_alloc_r2l_yr_g(i) = 0.0
      ctem_grd_yr%re_alloc_sr2l_yr_g(i)= 0.0
      ctem_grd_yr%nep_yr_g(i) = 0.0
      ctem_grd_yr%nepCMIP_yr_g(i) = 0.0
      ctem_grd_yr%nbp_yr_g(i) = 0.0
      ctem_grd_yr%hetrores_yr_g(i) = 0.0
      ctem_grd_yr%autores_yr_g(i) = 0.0
      ctem_grd_yr%rmrveg_yr_g(i) = 0.0
      ctem_grd_yr%litrfall_yr_g(i) = 0.0
      ctem_grd_yr%emit_co2_yr_g(i) = 0.0
      ctem_grd_yr%emit_co_yr_g(i) = 0.0
      ctem_grd_yr%emit_ch4_yr_g(i) = 0.0
      ctem_grd_yr%emit_nmhc_yr_g(i) = 0.0
      ctem_grd_yr%emit_h2_yr_g(i) = 0.0
      ctem_grd_yr%emit_nox_yr_g(i) = 0.0
      ctem_grd_yr%emit_n2o_yr_g(i) = 0.0
      ctem_grd_yr%emit_nh3_yr_g(i) = 0.0
      ctem_grd_yr%emit_pm25_yr_g(i) = 0.0
      ctem_grd_yr%emit_tpm_yr_g(i) = 0.0
      ctem_grd_yr%emit_tc_yr_g(i) = 0.0
      ctem_grd_yr%emit_bc_yr_g(i) = 0.0
      ctem_grd_yr%emit_oc_yr_g(i) = 0.0
      ctem_grd_yr%emit_so2_yr_g(i) = 0.0
      ctem_grd_yr%smfuncveg_yr_g(i) = 0.0
      ctem_grd_yr%drgtstrs_yr_g(i) = 0.0
      ctem_grd_yr%luc_emc_yr_g(i) = 0.0
      ctem_grd_yr%lucsocin_yr_g(i) = 0.0
      ctem_grd_yr%lucltrin_yr_g(i) = 0.0
      ctem_grd_yr%luc_emcn_yr_g(i) = 0.0
      ctem_grd_yr%lucsocinn_yr_g(i) = 0.0
      ctem_grd_yr%lucltrinn_yr_g(i) = 0.0
      ctem_grd_yr%burnfrac_yr_g(i) = 0.0
      ctem_grd_yr%timharvarea_yr_g(i) = 0.0  
      ctem_grd_yr%tileAge_yr_g(i) = 0.0   
      ctem_grd_yr%bterm_yr_g(i) = 0.0
      ctem_grd_yr%lterm_yr_g(i) = 0.0
      ctem_grd_yr%mterm_yr_g(i) = 0.0
      ctem_grd_yr%ch4WetSpec_yr_g(i)  = 0.0
      ctem_grd_yr%wetfdyn_yr_g(i)  = 0.0
      ctem_grd_yr%ch4WetDyn_yr_g(i)  = 0.0
      ctem_grd_yr%ch4soills_yr_g(i)  = 0.0
      ctem_grd_yr%peatdep_yr_g(i)  = 0.0
      ctem_grd_yr%peatSoilC_yr_g(i)  = 0.0
      ctem_grd_yr%cProduct_yr_g(i)  = 0.0
      ctem_grd_yr%nProduct_yr_g(i)  = 0.0
      ctem_grd_yr%fProductDecomp_yr_g(i)  = 0.0
      ctem_grd_yr%bnf_tot_yr_g(i) = 0.0
      ctem_grd_yr%bnf_free_yr_g(i) = 0.0
      ctem_grd_yr%bnf_ant_yr_g(i) = 0.0
      ctem_grd_yr%bnf_nat_yr_g(i) = 0.0
      ctem_grd_yr%nstress_yr_g(i) = 0.0
      ctem_grd_yr%nitrif_yr_g(i) = 0.0
      ctem_grd_yr%no_nit_yr_g(i) = 0.0
      ctem_grd_yr%no_denit_yr_g(i) = 0.0
      ctem_grd_yr%no_nitdenit_yr_g(i) = 0.0
      ctem_grd_yr%n2o_nit_yr_g(i) = 0.0
      ctem_grd_yr%n2o_denit_yr_g(i) = 0.0
      ctem_grd_yr%n2o_nitdenit_yr_g(i) = 0.0
      ctem_grd_yr%n2_denit_yr_g(i) = 0.0
      ctem_grd_yr%nvol_yr_g(i) = 0.0
      ctem_grd_yr%nleach_yr_g(i) = 0.0
      ctem_grd_yr%appl_fert_yr_g(i) = 0.0
      ctem_grd_yr%ndep_nh4_yr_g(i) = 0.0
      ctem_grd_yr%ndep_no3_yr_g(i) = 0.0
      ctem_grd_yr%nuptake_p_nh4_yr_g(i) = 0.0
      ctem_grd_yr%nuptake_p_no3_yr_g(i) = 0.0
      ctem_grd_yr%nuptake_a_actl_nh4_yr_g(i) = 0.0
      ctem_grd_yr%nuptake_a_actl_no3_yr_g(i) = 0.0
      ctem_grd_yr%nuptake_yr_g(i) = 0.0
      ctem_grd_yr%nalloc_l_yr_g(i) = 0.0
      ctem_grd_yr%nalloc_s_yr_g(i) = 0.0
      ctem_grd_yr%nalloc_r_yr_g(i) = 0.0
      ctem_grd_yr%nresorped_s_yr_g(i) = 0.0
      ctem_grd_yr%nresorped_r_yr_g(i) = 0.0
      ctem_grd_yr%nre_alloc_s2l_yr_g(i) = 0.0
      ctem_grd_yr%nre_alloc_r2l_yr_g(i) = 0.0
      ctem_grd_yr%nleafns2s_yr_g(i) = 0.0
      ctem_grd_yr%nstemns2s_yr_g(i) = 0.0
      ctem_grd_yr%nrootns2s_yr_g(i) = 0.0
      ctem_grd_yr%nlitr_l_yr_g(i) = 0.0
      ctem_grd_yr%nlitr_s_yr_g(i) = 0.0
      ctem_grd_yr%nlitr_r_yr_g(i) = 0.0
      ctem_grd_yr%nlitr_yr_g(i) = 0.0
      ctem_grd_yr%gl2bl_grass_nflux_yr_g(i) = 0.0
      ctem_grd_yr%nhumtrs_yr_g(i) = 0.0
      ctem_grd_yr%nmineral_litr_yr_g(i) = 0.0
      ctem_grd_yr%nmineral_humus_yr_g(i) = 0.0
      ctem_grd_yr%netnmineral_yr_g(i) = 0.0
      ctem_grd_yr%nimmobil_nh4_yr_g(i) = 0.0
      ctem_grd_yr%nimmobil_no3_yr_g(i) = 0.0
      ctem_grd_yr%fNnetland_yr_g(i) = 0.0

      do m = 1,nmtest
        ! Tile avg
        ctem_tile_yr%laimaxg_yr_t(i,m) = 0.0
        ctem_tile_yr%gleafmas_yr_t(i,m) = 0.0
        ctem_tile_yr%gleafmas_NS_yr_t(i,m) = 0.0
        ctem_tile_yr%gleafmass_yr_t(i,m) = 0.0
        ctem_tile_yr%bleafmas_yr_t(i,m) = 0.0
        ctem_tile_yr%stemmass_yr_t(i,m) = 0.0
        ctem_tile_yr%stemmass_NS_yr_t(i,m) = 0.0
        ctem_tile_yr%stemmasss_yr_t(i,m) = 0.0
        ctem_tile_yr%rootmass_yr_t(i,m) = 0.0
        ctem_tile_yr%rootmass_NS_yr_t(i,m) = 0.0
        ctem_tile_yr%rootmasss_yr_t(i,m) = 0.0
        ctem_tile_yr%tracerGLeafMass_yr_t(i,m) = 0.0
        ctem_tile_yr%tracerStemMass_yr_t(i,m) = 0.0
        ctem_tile_yr%tracerRootMass_yr_t(i,m) = 0.0
        ctem_tile_yr%litrmass_yr_t(i,m,1:ignd)=0.0
        ctem_tile_yr%soilcmas_yr_t(i,m,1:ignd)=0.0
        ctem_tile_yr%litres_yr_t(i,m,1:ignd)=0.0
        ctem_tile_yr%soilcres_yr_t(i,m,1:ignd)=0.0
        ctem_tile_yr%tracerLitrMass_yr_t(i,m,1:ignd)=0.0
        ctem_tile_yr%tracerSoilCMass_yr_t(i,m,1:ignd)=0.0        
        ctem_tile_yr%nh4_mass_yr_t(i,m) = 0.0
        ctem_tile_yr%no3_mass_yr_t(i,m) = 0.0
        ctem_tile_yr%ngleafmas_yr_t(i,m) = 0.0
        ctem_tile_yr%ngleafmas_NS_yr_t(i,m) = 0.0
        ctem_tile_yr%ngleafmass_yr_t(i,m) = 0.0
        ctem_tile_yr%nbleafmas_yr_t(i,m)  = 0.0
        ctem_tile_yr%nstemmass_yr_t(i,m) = 0.0
        ctem_tile_yr%nstemmass_NS_yr_t(i,m)= 0.0
        ctem_tile_yr%nstemmasss_yr_t(i,m) = 0.0
        ctem_tile_yr%nrootmass_yr_t(i,m) = 0.0
        ctem_tile_yr%nrootmass_NS_yr_t(i,m)= 0.0
        ctem_tile_yr%nrootmasss_yr_t(i,m) = 0.0
        ctem_tile_yr%nvgbiomas_yr_t(i,m) = 0.0
        ctem_tile_yr%ndemand_wp_npp_yr_t(i,m) = 0.0
        ctem_tile_yr%c2n_l_yr_t(i,m) = 0.0
        ctem_tile_yr%c2n_s_yr_t(i,m) = 0.0
        ctem_tile_yr%c2n_r_yr_t(i,m) = 0.0
        ctem_tile_yr%c2n_wp_yr_t(i,m) = 0.0
        ctem_tile_yr%c2n_litr_yr_t(i,m) = 0.0
        ctem_tile_yr%c2n_humus_yr_t(i,m) = 0.0
        ctem_tile_yr%nlitrmass_yr_t(i,m) = 0.0
        ctem_tile_yr%soilnmas_yr_t(i,m) = 0.0
        ctem_tile_yr%vgbiomas_yr_t(i,m) = 0.0
        ctem_tile_yr%totcmass_yr_t(i,m) = 0.0
        ctem_tile_yr%veghght_yr_t(i,m) = 0.0
        ctem_tile_yr%npp_yr_t(i,m) = 0.0
        ctem_tile_yr%gpp_yr_t(i,m) = 0.0
        ctem_tile_yr%vcmax0_yr_t(i,m) = 0.0
        ctem_tile_yr%leafns2s_yr_t(i,m) = 0.0
        ctem_tile_yr%stemns2s_yr_t(i,m) = 0.0
        ctem_tile_yr%rootns2s_yr_t(i,m) = 0.0
        ctem_tile_yr%re_alloc_s2l_yr_t(i,m) = 0.0
        ctem_tile_yr%re_alloc_r2l_yr_t(i,m) = 0.0
        ctem_tile_yr%re_alloc_sr2l_yr_t(i,m) = 0.0
        ctem_tile_yr%nep_yr_t(i,m) = 0.0
        ctem_tile_yr%nepCMIP_yr_t(i,m) = 0.0
        ctem_tile_yr%nbp_yr_t(i,m) = 0.0
        ctem_tile_yr%hetrores_yr_t(i,m) = 0.0
        ctem_tile_yr%autores_yr_t(i,m) = 0.0
        ctem_tile_yr%rmrveg_yr_t(i,m) = 0.0
        ctem_tile_yr%litrfall_yr_t(i,m) = 0.0
        ctem_tile_yr%emit_co2_yr_t(i,m) = 0.0
        ctem_tile_yr%emit_co_yr_t(i,m) = 0.0
        ctem_tile_yr%emit_ch4_yr_t(i,m) = 0.0
        ctem_tile_yr%emit_nmhc_yr_t(i,m) = 0.0
        ctem_tile_yr%emit_h2_yr_t(i,m) = 0.0
        ctem_tile_yr%emit_nox_yr_t(i,m) = 0.0
        ctem_tile_yr%emit_n2o_yr_t(i,m) = 0.0
        ctem_tile_yr%emit_nh3_yr_t(i,m) = 0.0
        ctem_tile_yr%emit_pm25_yr_t(i,m) = 0.0
        ctem_tile_yr%emit_tpm_yr_t(i,m) = 0.0
        ctem_tile_yr%emit_tc_yr_t(i,m) = 0.0
        ctem_tile_yr%emit_bc_yr_t(i,m) = 0.0
        ctem_tile_yr%emit_oc_yr_t(i,m) = 0.0
        ctem_tile_yr%emit_so2_yr_t(i,m) = 0.0
        ctem_tile_yr%smfuncveg_yr_t(i,m) = 0.0
        ctem_tile_yr%luc_emc_yr_t(i,m) = 0.0
        ctem_tile_yr%lucsocin_yr_t(i,m) = 0.0
        ctem_tile_yr%lucltrin_yr_t(i,m) = 0.0
        ctem_tile_yr%luc_emcn_yr_t(i,m) = 0.0
        ctem_tile_yr%lucsocinn_yr_t(i,m) = 0.0
        ctem_tile_yr%lucltrinn_yr_t(i,m) = 0.0
        ctem_tile_yr%burnfrac_yr_t(i,m) = 0.0
        ctem_tile_yr%timharvarea_yr_t(i,m) = 0.0  
        ctem_tile_yr%tileAge_yr_t(i,m) = 0.0   
        ctem_tile_yr%bterm_yr_t(i,m) = 0.0
        ctem_tile_yr%lterm_yr_t(i,m) = 0.0
        ctem_tile_yr%mterm_yr_t(i,m) = 0.0
        ctem_tile_yr%ch4WetSpec_yr_t(i,m)  = 0.0
        ctem_tile_yr%wetfdyn_yr_t(i,m)  = 0.0
        ctem_tile_yr%ch4WetDyn_yr_t(i,m)  = 0.0
        ctem_tile_yr%ch4soills_yr_t(i,m)  = 0.0
        ctem_tile_yr%peatdep_yr_t(i,m)  = 0.0
        ctem_tile_yr%peatSoilC_yr_t(i,m)  = 0.0
        ctem_tile_yr%fProductDecomp_yr_t(i,m) = 0.0
        ctem_tile_yr%bnf_tot_yr_t(i,m) = 0.0
        ctem_tile_yr%bnf_free_yr_t(i,m) = 0.0
        ctem_tile_yr%bnf_ant_yr_t(i,m) = 0.0
        ctem_tile_yr%bnf_nat_yr_t(i,m) = 0.0
        ctem_tile_yr%nstress_yr_t(i,m) = 0.0
        ctem_tile_yr%nitrif_yr_t(i,m) = 0.0
        ctem_tile_yr%no_nit_yr_t(i,m) = 0.0
        ctem_tile_yr%no_denit_yr_t(i,m) = 0.0
        ctem_tile_yr%no_nitdenit_yr_t(i,m) = 0.0
        ctem_tile_yr%n2o_nit_yr_t(i,m) = 0.0
        ctem_tile_yr%n2o_denit_yr_t(i,m) = 0.0
        ctem_tile_yr%n2o_nitdenit_yr_t(i,m) = 0.0
        ctem_tile_yr%n2_denit_yr_t(i,m) = 0.0
        ctem_tile_yr%nvol_yr_t(i,m) = 0.0
        ctem_tile_yr%nleach_yr_t(i,m) = 0.0
        ctem_tile_yr%appl_fert_yr_t(i,m) = 0.0
        ctem_tile_yr%ndep_nh4_yr_t(i,m) = 0.0
        ctem_tile_yr%ndep_no3_yr_t(i,m) = 0.0
        ctem_tile_yr%nuptake_p_nh4_yr_t(i,m) = 0.0
        ctem_tile_yr%nuptake_p_no3_yr_t(i,m) = 0.0
        ctem_tile_yr%nuptake_a_actl_nh4_yr_t(i,m) = 0.0
        ctem_tile_yr%nuptake_a_actl_no3_yr_t(i,m) = 0.0
        ctem_tile_yr%nuptake_yr_t(i,m) = 0.0
        ctem_tile_yr%nalloc_l_yr_t(i,m) = 0.0
        ctem_tile_yr%nalloc_s_yr_t(i,m) = 0.0
        ctem_tile_yr%nalloc_r_yr_t(i,m) = 0.0
        ctem_tile_yr%nresorped_s_yr_t(i,m) = 0.0
        ctem_tile_yr%nresorped_r_yr_t(i,m) = 0.0
        ctem_tile_yr%nre_alloc_s2l_yr_t(i,m) = 0.0
        ctem_tile_yr%nre_alloc_r2l_yr_t(i,m) = 0.0
        ctem_tile_yr%nleafns2s_yr_t(i,m) = 0.0
        ctem_tile_yr%nstemns2s_yr_t(i,m) = 0.0
        ctem_tile_yr%nrootns2s_yr_t(i,m) = 0.0
        ctem_tile_yr%nlitr_l_yr_t(i,m) = 0.0
        ctem_tile_yr%nlitr_s_yr_t(i,m) = 0.0
        ctem_tile_yr%nlitr_r_yr_t(i,m) = 0.0
        ctem_tile_yr%nlitr_yr_t(i,m) = 0.0
        ctem_tile_yr%gl2bl_grass_nflux_yr_t(i,m) = 0.0
        ctem_tile_yr%nhumtrs_yr_t(i,m) = 0.0
        ctem_tile_yr%nmineral_litr_yr_t(i,m) = 0.0
        ctem_tile_yr%nmineral_humus_yr_t(i,m) = 0.0
        ctem_tile_yr%netnmineral_yr_t(i,m) = 0.0
        ctem_tile_yr%nimmobil_nh4_yr_t(i,m) = 0.0
        ctem_tile_yr%nimmobil_no3_yr_t(i,m) = 0.0
        ctem_tile_yr%fNnetland_yr_t(i,m) = 0.0
        ctem_yr%timharvarea_yr(i,m) = 0.0  
        ctem_yr%tileAge_yr(i,m) = 0.0   

        do j = 1,icc
          ! per pft
          ctem_yr%laimaxg_yr(i,m,j) = 0.0
          ctem_yr%gleafmas_yr(i,m,j) = 0.0
          ctem_yr%gleafmas_NS_yr(i,m,j) = 0.0
          ctem_yr%gleafmass_yr(i,m,j) = 0.0
          ctem_yr%bleafmas_yr(i,m,j) = 0.0
          ctem_yr%stemmass_yr(i,m,j) = 0.0
          ctem_yr%stemmass_NS_yr(i,m,j) = 0.0
          ctem_yr%stemmasss_yr(i,m,j) = 0.0
          ctem_yr%rootmass_yr(i,m,j) = 0.0
          ctem_yr%rootmass_NS_yr(i,m,j) = 0.0
          ctem_yr%rootmasss_yr(i,m,j) = 0.0
          ctem_yr%tracerGLeafMass_yr(i,m,j) = 0.0
          ctem_yr%tracerStemMass_yr(i,m,j) = 0.0
          ctem_yr%tracerRootMass_yr(i,m,j) = 0.0
          ctem_yr%litrmass_yr(i,m,j,1:ignd)=0.0
          ctem_yr%soilcmas_yr(i,m,j,1:ignd)=0.0
          ctem_yr%litres_yr(i,m,j,1:ignd)=0.0
          ctem_yr%soilcres_yr(i,m,j,1:ignd)=0.0
          ctem_yr%tracerLitrMass_yr(i,m,j,1:ignd)=0.0
          ctem_yr%tracerSoilCMass_yr(i,m,j,1:ignd)=0.0
          ctem_yr%nh4_mass_yr(i,m,j) = 0.0
          ctem_yr%no3_mass_yr(i,m,j) = 0.0
          ctem_yr%ngleafmas_yr(i,m,j) = 0.0
          ctem_yr%ngleafmas_NS_yr(i,m,j) = 0.0
          ctem_yr%ngleafmass_yr(i,m,j) = 0.0
          ctem_yr%nbleafmas_yr(i,m,j) = 0.0
          ctem_yr%nstemmass_yr(i,m,j) = 0.0
          ctem_yr%nstemmass_NS_yr(i,m,j) = 0.0
          ctem_yr%nstemmasss_yr(i,m,j) = 0.0
          ctem_yr%nrootmass_yr(i,m,j) = 0.0
          ctem_yr%nrootmass_NS_yr(i,m,j) = 0.0
          ctem_yr%nrootmasss_yr(i,m,j) = 0.0
          ctem_yr%nvgbiomas_yr(i,m,j) = 0.0
          ctem_yr%ndemand_wp_npp_yr(i,m,j) = 0.0
          ctem_yr%c2n_l_yr(i,m,j) = 0.0
          ctem_yr%c2n_s_yr(i,m,j) = 0.0
          ctem_yr%c2n_r_yr(i,m,j) = 0.0
          ctem_yr%c2n_wp_yr(i,m,j) = 0.0
          ctem_yr%c2n_litr_yr(i,m,j) = 0.0
          ctem_yr%c2n_humus_yr(i,m,j) = 0.0
          ctem_yr%nlitrmass_yr(i,m,j) = 0.0
          ctem_yr%soilnmas_yr(i,m,j) = 0.0
          ctem_yr%vgbiomas_yr(i,m,j) = 0.0
          ctem_yr%totcmass_yr(i,m,j) = 0.0
          ctem_yr%veghght_yr(i,m,j) = 0.0
          ctem_yr%cc_yr(i,m,j) = 0.0
          ctem_yr%mm_yr(i,m,j) = 0.0
          ctem_yr%npp_yr(i,m,j) = 0.0
          ctem_yr%gpp_yr(i,m,j) = 0.0
          ctem_yr%vcmax0_yr(i,m,j) = 0.0
          ctem_yr%leafns2s_yr(i,m,j) = 0.0
          ctem_yr%stemns2s_yr(i,m,j) = 0.0
          ctem_yr%rootns2s_yr(i,m,j) = 0.0
          ctem_yr%re_alloc_s2l_yr(i,m,j) = 0.0
          ctem_yr%re_alloc_r2l_yr(i,m,j) = 0.0
          ctem_yr%re_alloc_sr2l_yr(i,m,j) = 0.0
          ctem_yr%nep_yr(i,m,j) = 0.0
          ctem_yr%nepCMIP_yr(i,m,j) = 0.0
          ctem_yr%nbp_yr(i,m,j) = 0.0
          ctem_yr%hetrores_yr(i,m,j) = 0.0
          ctem_yr%autores_yr(i,m,j) = 0.0
          ctem_yr%rmrveg_yr(i,m,j) = 0.0
          ctem_yr%litrfall_yr(i,m,j) = 0.0
          ctem_yr%emit_co2_yr(i,m,j) = 0.0
          ctem_yr%emit_co_yr(i,m,j) = 0.0
          ctem_yr%emit_ch4_yr(i,m,j) = 0.0
          ctem_yr%emit_nmhc_yr(i,m,j) = 0.0
          ctem_yr%emit_h2_yr(i,m,j) = 0.0
          ctem_yr%emit_nox_yr(i,m,j) = 0.0
          ctem_yr%emit_n2o_yr(i,m,j) = 0.0
          ctem_yr%emit_nh3_yr(i,m,j) = 0.0
          ctem_yr%emit_pm25_yr(i,m,j) = 0.0
          ctem_yr%emit_tpm_yr(i,m,j) = 0.0
          ctem_yr%emit_tc_yr(i,m,j) = 0.0
          ctem_yr%emit_bc_yr(i,m,j) = 0.0
          ctem_yr%emit_oc_yr(i,m,j) = 0.0
          ctem_yr%emit_so2_yr(i,m,j) = 0.0
          ctem_yr%bterm_yr(i,m,j) = 0.0
          ctem_yr%mterm_yr(i,m,j) = 0.0
          ctem_yr%burnfrac_yr(i,m,j) = 0.0
          ctem_yr%smfuncveg_yr(i,m,j) = 0.0
          ctem_yr%drgtstrs_yr(i,m,j) = 0.0
          ctem_yr%bnf_tot_yr(i,m,j) = 0.0
          ctem_yr%bnf_free_yr(i,m,j) = 0.0
          ctem_yr%bnf_ant_yr(i,m,j) = 0.0
          ctem_yr%bnf_nat_yr(i,m,j) = 0.0
          ctem_yr%nstress_yr(i,m,j) = 0.0
          ctem_yr%nitrif_yr(i,m,j) = 0.0
          ctem_yr%no_nit_yr(i,m,j) = 0.0
          ctem_yr%no_denit_yr(i,m,j) = 0.0
          ctem_yr%no_nitdenit_yr(i,m,j) = 0.0
          ctem_yr%n2o_nit_yr(i,m,j) = 0.0
          ctem_yr%n2o_denit_yr(i,m,j) = 0.0
          ctem_yr%n2o_nitdenit_yr(i,m,j) = 0.0
          ctem_yr%n2_denit_yr(i,m,j) = 0.0
          ctem_yr%nvol_yr(i,m,j) = 0.0
          ctem_yr%nleach_yr(i,m,j) = 0.0
          ctem_yr%appl_fert_yr(i,m,j) = 0.0
          ctem_yr%ndep_nh4_yr(i,m,j) = 0.0
          ctem_yr%ndep_no3_yr(i,m,j) = 0.0
          ctem_yr%nuptake_p_nh4_yr(i,m,j) = 0.0
          ctem_yr%nuptake_p_no3_yr(i,m,j) = 0.0
          ctem_yr%nuptake_a_actl_nh4_yr(i,m,j) = 0.0
          ctem_yr%nuptake_a_actl_no3_yr(i,m,j) = 0.0
          ctem_yr%nuptake_yr(i,m,j) = 0.0
          ctem_yr%nalloc_l_yr(i,m,j) = 0.0
          ctem_yr%nalloc_s_yr(i,m,j) = 0.0
          ctem_yr%nalloc_r_yr(i,m,j) = 0.0
          ctem_yr%nresorped_s_yr(i,m,j) = 0.0
          ctem_yr%nresorped_r_yr(i,m,j) = 0.0
          ctem_yr%nre_alloc_s2l_yr(i,m,j) = 0.0
          ctem_yr%nre_alloc_r2l_yr(i,m,j) = 0.0
          ctem_yr%nleafns2s_yr(i,m,j) = 0.0
          ctem_yr%nstemns2s_yr(i,m,j) = 0.0
          ctem_yr%nrootns2s_yr(i,m,j) = 0.0
          ctem_yr%nlitr_l_yr(i,m,j) = 0.0
          ctem_yr%nlitr_s_yr(i,m,j) = 0.0
          ctem_yr%nlitr_r_yr(i,m,j) = 0.0
          ctem_yr%nlitr_yr(i,m,j) = 0.0
          ctem_yr%gl2bl_grass_nflux_yr(i,m,j) = 0.0
          ctem_yr%nhumtrs_yr(i,m,j) = 0.0
          ctem_yr%nmineral_litr_yr(i,m,j) = 0.0
          ctem_yr%nmineral_humus_yr(i,m,j) = 0.0
          ctem_yr%netnmineral_yr(i,m,j) = 0.0
          ctem_yr%nimmobil_nh4_yr(i,m,j) = 0.0
          ctem_yr%nimmobil_no3_yr(i,m,j) = 0.0
          ctem_yr%fNnetland_yr(i,m,j) = 0.0
        end do

        ctem_yr%hetrores_yr(i,m,iccp1) = 0.0
        ctem_yr%nep_yr(i,m,iccp1) = 0.0
        ctem_yr%nepCMIP_yr(i,m,iccp1) = 0.0
        ctem_yr%nbp_yr(i,m,iccp1) = 0.0
        ctem_yr%totcmass_yr(i,m,iccp1) = 0.0

        ctem_yr%litres_yr(i,m,iccp1,1:ignd)=0.0
        ctem_yr%soilcres_yr(i,m,iccp1,1:ignd)=0.0
        ctem_yr%litrmass_yr(i,m,iccp1,1:ignd)=0.0
        ctem_yr%soilcmas_yr(i,m,iccp1,1:ignd)=0.0
        ctem_yr%tracerLitrMass_yr(i,m,iccp2,1:ignd)=0.0
        ctem_yr%tracerSoilCMass_yr(i,m,iccp2,1:ignd)=0.0
        ctem_yr%litres_yr(i,m,iccp2,1:ignd)=0.0
        ctem_yr%soilcres_yr(i,m,iccp2,1:ignd)=0.0
        ctem_yr%bnf_tot_yr(i,m,iccp1) = 0.0
        ctem_yr%bnf_free_yr(i,m,iccp1) = 0.0
        ctem_yr%nitrif_yr(i,m,iccp1) = 0.0
        ctem_yr%no_nit_yr(i,m,iccp1) = 0.0
        ctem_yr%no_denit_yr(i,m,iccp1) = 0.0
        ctem_yr%no_nitdenit_yr(i,m,iccp1) = 0.0
        ctem_yr%n2o_nit_yr(i,m,iccp1) = 0.0
        ctem_yr%n2o_denit_yr(i,m,iccp1) = 0.0
        ctem_yr%n2o_nitdenit_yr(i,m,iccp1) = 0.0
        ctem_yr%n2_denit_yr(i,m,iccp1) = 0.0
        ctem_yr%nvol_yr(i,m,iccp1) = 0.0
        ctem_yr%nleach_yr(i,m,iccp1) = 0.0
        ctem_yr%nh4_mass_yr(i,m,iccp1) = 0.0
        ctem_yr%no3_mass_yr(i,m,iccp1) = 0.0
        ctem_yr%nlitrmass_yr(i,m,iccp1) = 0.0
        ctem_yr%soilnmas_yr(i,m,iccp1) = 0.0
        ctem_yr%nlitrmass_yr(i,m,iccp2) = 0.0
        ctem_yr%soilnmas_yr(i,m,iccp2) = 0.0
        ctem_yr%appl_fert_yr(i,m,iccp1) = 0.0
        ctem_yr%ndep_nh4_yr(i,m,iccp1) = 0.0
        ctem_yr%ndep_no3_yr(i,m,iccp1) = 0.0
        ctem_yr%c2n_litr_yr(i,m,iccp1) = 0.0
        ctem_yr%c2n_humus_yr(i,m,iccp1) = 0.0
        ctem_yr%nhumtrs_yr(i,m,iccp1) = 0.0
        ctem_yr%nmineral_litr_yr(i,m,iccp1) = 0.0
        ctem_yr%nmineral_humus_yr(i,m,iccp1) = 0.0
        ctem_yr%netnmineral_yr(i,m,iccp1) = 0.0
        ctem_yr%nimmobil_nh4_yr(i,m,iccp1) = 0.0
        ctem_yr%nimmobil_no3_yr(i,m,iccp1) = 0.0
        ctem_yr%fNnetland_yr(i,m,iccp1) = 0.0

      end do ! nmtest
    end do ! nltest

  end subroutine resetYearEnd
  !! @}
  !=================================================================================

  !==================================================
  !> \ingroup ctemOutputVars_ctemDiagnosticDump
  !! @{
  !> dumps all the ctemOutputVars variables for diagnostic purposes.
  subroutine ctemOutputsDump

    implicit none

    print *, 'begin ctem outputs dump'
    print *, 'laimaxg_mo ', ctem_mo%laimaxg_mo
    print *, 'gleafmas_mo ', ctem_mo%gleafmas_mo
    print *, 'bleafmas_mo ', ctem_mo%bleafmas_mo
    print *, 'gleafmas_NS_mo ', ctem_mo%gleafmas_NS_mo
    print *, 'gleafmass_mo ', ctem_mo%gleafmass_mo
    print *, 'stemmass_mo ', ctem_mo%stemmass_mo
    print *, 'stemmass_NS_mo ', ctem_mo%stemmass_NS_mo
    print *, 'stemmasss_mo ', ctem_mo%stemmasss_mo
    print *, 'rootmass_mo ', ctem_mo%rootmass_mo
    print *, 'rootmass_NS_mo ', ctem_mo%rootmass_NS_mo
    print *, 'rootmasss_mo ', ctem_mo%rootmasss_mo
    print *, 'rootdpth_mo ', ctem_mo%rootdpth_mo
    print *, 'litrfallveg_mo ', ctem_mo%litrfallveg_mo
    print *, 'humiftrsveg_mo ', ctem_mo%humiftrsveg_mo
    print *, 'tltrleaf_mo ', ctem_mo%tltrleaf_mo
    print *, 'tltrstem_mo ', ctem_mo%tltrstem_mo
    print *, 'tltrroot_mo ', ctem_mo%tltrroot_mo
    print *, 'npp_mo ', ctem_mo%npp_mo
    print *, 'gpp_mo ', ctem_mo%gpp_mo
    print *, 'vcmax0_mo ', ctem_mo%vcmax0_mo
    print *, 'vgbiomas_mo ', ctem_mo%vgbiomas_mo
    print *, 'autores_mo ', ctem_mo%autores_mo
    print *, 'soilres_mo ', ctem_mo%soilres_mo
    print *, 'totcmass_mo ', ctem_mo%totcmass_mo
    print *, 'nep_mo ', ctem_mo%nep_mo
    print *, 'hetrores_mo ', ctem_mo%hetrores_mo
    print *, 'nbp_mo ', ctem_mo%nbp_mo
    print *, 'emit_co2_mo ', ctem_mo%emit_co2_mo
    print *, 'emit_co_mo ', ctem_mo%emit_co_mo
    print *, 'emit_ch4_mo ', ctem_mo%emit_ch4_mo
    print *, 'emit_nmhc_mo ', ctem_mo%emit_nmhc_mo
    print *, 'emit_h2_mo ', ctem_mo%emit_h2_mo
    print *, 'emit_nox_mo ', ctem_mo%emit_nox_mo
    print *, 'emit_n2o_mo ', ctem_mo%emit_n2o_mo
    print *, 'emit_pm25_mo ', ctem_mo%emit_pm25_mo
    print *, 'emit_tpm_mo ', ctem_mo%emit_tpm_mo
    print *, 'emit_tc_mo ', ctem_mo%emit_tc_mo
    print *, 'emit_bc_mo ', ctem_mo%emit_bc_mo
    print *, 'emit_oc_mo ', ctem_mo%emit_oc_mo
    print *, 'emit_so2_mo ', ctem_mo%emit_so2_mo
    print *, 'burnfrac_mo ', ctem_mo%burnfrac_mo
    print *, 'bterm_mo ', ctem_mo%bterm_mo
    print *, 'mterm_mo ', ctem_mo%mterm_mo
    print *, 'smfuncveg_mo ', ctem_mo%smfuncveg_mo
    print *, 'nh4_mass_mo ', ctem_mo%nh4_mass_mo
    print *, 'no3_mass_mo ', ctem_mo%no3_mass_mo
    print *, 'ngleafmas_mo ', ctem_mo%ngleafmas_mo
    print *, 'ngleafmas_NS_mo ', ctem_mo%ngleafmas_NS_mo
    print *, 'ngleafmass_mo ', ctem_mo%ngleafmass_mo
    print *, 'nbleafmas_mo ', ctem_mo%nbleafmas_mo
    print *, 'nstemmass_mo ', ctem_mo%nstemmass_mo
    print *, 'nstemmass_NS_mo ', ctem_mo%nstemmass_NS_mo
    print *, 'nstemmasss_mo ', ctem_mo%nstemmasss_mo
    print *, 'nrootmass_mo ', ctem_mo%nrootmass_mo
    print *, 'nrootmass_NS_mo ', ctem_mo%nrootmass_NS_mo
    print *, 'nrootmasss_mo ', ctem_mo%nrootmasss_mo
    print *, 'nlitrmass_mo ', ctem_mo%nlitrmass_mo
    print *, 'soilnmas_mo ', ctem_mo%soilnmas_mo
    print *, 'nvgbiomas_mo ', ctem_mo%nvgbiomas_mo
    print *, 'litrmass_mo ', ctem_mo%litrmass_mo
    print *, 'soilcmas_mo ', ctem_mo%soilcmas_mo
    print *, 'litres_mo ', ctem_mo%litres_mo
    print *, 'soilcres_mo ', ctem_mo%soilcres_mo
    print *, 'leafns2s_mo ', ctem_mo%leafns2s_mo
    print *, 'stemns2s_mo ', ctem_mo%stemns2s_mo
    print *, 'rootns2s_mo ', ctem_mo%rootns2s_mo
    print *, 're_alloc_s2l_mo ', ctem_mo%re_alloc_s2l_mo
    print *, 're_alloc_r2l_mo ', ctem_mo%re_alloc_r2l_mo
    print *, 're_alloc_sr2l_mo ', ctem_mo%re_alloc_sr2l_mo
    print *, 'bnf_tot_mo ', ctem_mo%bnf_tot_mo
    print *, 'bnf_free_mo ', ctem_mo%bnf_free_mo
    print *, 'bnf_ant_mo ', ctem_mo%bnf_ant_mo
    print *, 'bnf_nat_mo ', ctem_mo%bnf_nat_mo
    print *, 'nstress_mo ', ctem_mo%nstress_mo
    print *, 'nitrif_mo ', ctem_mo%nitrif_mo
    print *, 'no_nit_mo ', ctem_mo%no_nit_mo
    print *, 'no_denit_mo ', ctem_mo%no_denit_mo
    print *, 'no_nitdenit_mo ', ctem_mo%no_nitdenit_mo
    print *, 'n2o_nit_mo ', ctem_mo%n2o_nit_mo
    print *, 'n2o_denit_mo ', ctem_mo%n2o_denit_mo
    print *, 'n2o_nitdenit_mo ', ctem_mo%n2o_nitdenit_mo
    print *, 'n2_denit_mo ', ctem_mo%n2_denit_mo
    print *, 'nvol_mo ', ctem_mo%nvol_mo
    print *, 'nleach_mo ', ctem_mo%nleach_mo
    print *, 'appl_fert_mo ', ctem_mo%appl_fert_mo
    print *, 'ndep_nh4_mo ', ctem_mo%ndep_nh4_mo
    print *, 'ndep_no3_mo ', ctem_mo%ndep_no3_mo
    print *, 'ndemand_wp_npp_mo ', ctem_mo%ndemand_wp_npp_mo
    print *, 'nuptake_p_nh4_mo ', ctem_mo%nuptake_p_nh4_mo
    print *, 'nuptake_p_no3_mo ', ctem_mo%nuptake_p_no3_mo
    print *, 'nuptake_a_actl_nh4_mo ', ctem_mo%nuptake_a_actl_nh4_mo
    print *, 'nuptake_a_actl_no3_mo ', ctem_mo%nuptake_a_actl_no3_mo
    print *, 'nuptake_mo ', ctem_mo%nuptake_mo
    print *, 'nleafns2s_mo ', ctem_mo%nleafns2s_mo
    print *, 'nstemns2s_mo ', ctem_mo%nstemns2s_mo
    print *, 'nrootns2s_mo ', ctem_mo%nrootns2s_mo
    print *, 'nalloc_l_mo ', ctem_mo%nalloc_l_mo
    print *, 'nalloc_s_mo ', ctem_mo%nalloc_s_mo
    print *, 'nalloc_r_mo ', ctem_mo%nalloc_r_mo
    print *, 'nresorped_s_mo ', ctem_mo%nresorped_s_mo
    print *, 'nresorped_r_mo ', ctem_mo%nresorped_r_mo
    print *, 'nre_alloc_s2l_mo ', ctem_mo%nre_alloc_s2l_mo
    print *, 'nre_alloc_r2l_mo ', ctem_mo%nre_alloc_r2l_mo
    print *, 'nlitr_l_mo ', ctem_mo%nlitr_l_mo
    print *, 'nlitr_s_mo ', ctem_mo%nlitr_s_mo
    print *, 'nlitr_r_mo ', ctem_mo%nlitr_r_mo
    print *, 'nlitr_mo ', ctem_mo%nlitr_mo
    print *, 'gl2bl_grass_nflux_mo ', ctem_mo%gl2bl_grass_nflux_mo
    print *, 'c2n_l_mo ', ctem_mo%c2n_l_mo
    print *, 'c2n_s_mo ', ctem_mo%c2n_s_mo
    print *, 'c2n_r_mo ', ctem_mo%c2n_r_mo
    print *, 'c2n_wp_mo ', ctem_mo%c2n_wp_mo
    print *, 'c2n_litr_mo ', ctem_mo%c2n_litr_mo
    print *, 'c2n_humus_mo ', ctem_mo%c2n_humus_mo
    print *, 'nhumtrs_mo ', ctem_mo%nhumtrs_mo
    print *, 'nmineral_litr_mo ', ctem_mo%nmineral_litr_mo
    print *, 'nmineral_humus_mo ', ctem_mo%nmineral_humus_mo
    print *, 'netnmineral_mo ', ctem_mo%netnmineral_mo
    print *, 'nimmobil_nh4_mo ', ctem_mo%nimmobil_nh4_mo
    print *, 'nimmobil_no3_mo ', ctem_mo%nimmobil_no3_mo
    print *, 'fNnetland_mo ', ctem_mo%fNnetland_mo

    print *, 'laimaxg_mo_g ', ctem_grd_mo%laimaxg_mo_g
    print *, 'gleafmas_mo_g ', ctem_grd_mo%gleafmas_mo_g
    print *, 'bleafmas_mo_g ', ctem_grd_mo%bleafmas_mo_g
    print *, 'gleafmas_NS_mo_g ', ctem_grd_mo%gleafmas_NS_mo_g
    print *, 'gleafmass_mo_g ', ctem_grd_mo%gleafmass_mo_g
    print *, 'stemmass_mo_g ', ctem_grd_mo%stemmass_mo_g
    print *, 'stemmass_NS_mo_g ', ctem_grd_mo%stemmass_NS_mo_g
    print *, 'stemmasss_mo_g ', ctem_grd_mo%stemmasss_mo_g
    print *, 'rootmass_mo_g ', ctem_grd_mo%rootmass_mo_g
    print *, 'rootmass_NS_mo_g ', ctem_grd_mo%rootmass_NS_mo_g
    print *, 'rootmasss_mo_g ', ctem_grd_mo%rootmasss_mo_g
    print *, 'nh4_mass_mo_g ', ctem_grd_mo%nh4_mass_mo_g
    print *, 'no3_mass_mo_g ', ctem_grd_mo%no3_mass_mo_g
    print *, 'ngleafmas_mo_g ', ctem_grd_mo%ngleafmas_mo_g
    print *, 'ngleafmas_NS_mo_g ', ctem_grd_mo%ngleafmas_NS_mo_g
    print *, 'ngleafmass_mo_g ', ctem_grd_mo%ngleafmass_mo_g
    print *, 'nbleafmas_mo_g ', ctem_grd_mo%nbleafmas_mo_g
    print *, 'nstemmass_mo_g ', ctem_grd_mo%nstemmass_mo_g
    print *, 'nstemmass_NS_mo_g ', ctem_grd_mo%nstemmass_NS_mo_g
    print *, 'nstemmasss_mo_g ', ctem_grd_mo%nstemmasss_mo_g
    print *, 'nrootmass_mo_g ', ctem_grd_mo%nrootmass_mo_g
    print *, 'nrootmass_NS_mo_g ', ctem_grd_mo%nrootmass_NS_mo_g
    print *, 'nrootmasss_mo_g ', ctem_grd_mo%nrootmasss_mo_g
    print *, 'nlitrmass_mo_g ', ctem_grd_mo%nlitrmass_mo_g
    print *, 'soilnmas_mo_g ', ctem_grd_mo%soilnmas_mo_g
    print *, 'nvgbiomas_mo_g ', ctem_grd_mo%nvgbiomas_mo_g
    print *, 'litrfall_mo_g ', ctem_grd_mo%litrfall_mo_g
    print *, 'humiftrs_mo_g ', ctem_grd_mo%humiftrs_mo_g
    print *, 'tltrleaf_mo_g ', ctem_grd_mo%tltrleaf_mo_g
    print *, 'tltrstem_mo_g ', ctem_grd_mo%tltrstem_mo_g
    print *, 'tltrroot_mo_g ', ctem_grd_mo%tltrroot_mo_g
    print *, 'npp_mo_g ', ctem_grd_mo%npp_mo_g
    print *, 'gpp_mo_g ', ctem_grd_mo%gpp_mo_g
    print *, 'vcmax0_mo_g ', ctem_grd_mo%vcmax0_mo_g
    print *, 'nep_mo_g ', ctem_grd_mo%nep_mo_g
    print *, 'nbp_mo_g ', ctem_grd_mo%nbp_mo_g
    print *, 'hetrores_mo_g ', ctem_grd_mo%hetrores_mo_g
    print *, 'autores_mo_g ', ctem_grd_mo%autores_mo_g
    print *, 'soilres_mo_g ', ctem_grd_mo%soilres_mo_g
    print *, 'vgbiomas_mo_g ', ctem_grd_mo%vgbiomas_mo_g
    print *, 'totcmass_mo_g ', ctem_grd_mo%totcmass_mo_g
    print *, 'emit_co2_mo_g ', ctem_grd_mo%emit_co2_mo_g
    print *, 'emit_co_mo_g ', ctem_grd_mo%emit_co_mo_g
    print *, 'emit_ch4_mo_g ', ctem_grd_mo%emit_ch4_mo_g
    print *, 'emit_nmhc_mo_g ', ctem_grd_mo%emit_nmhc_mo_g
    print *, 'emit_h2_mo_g ', ctem_grd_mo%emit_h2_mo_g
    print *, 'emit_nox_mo_g ', ctem_grd_mo%emit_nox_mo_g
    print *, 'emit_n2o_mo_g ', ctem_grd_mo%emit_n2o_mo_g
    print *, 'emit_pm25_mo_g ', ctem_grd_mo%emit_pm25_mo_g
    print *, 'emit_tpm_mo_g ', ctem_grd_mo%emit_tpm_mo_g
    print *, 'emit_tc_mo_g ', ctem_grd_mo%emit_tc_mo_g
    print *, 'emit_bc_mo_g ', ctem_grd_mo%emit_bc_mo_g
    print *, 'emit_oc_mo_g ', ctem_grd_mo%emit_oc_mo_g
    print *, 'emit_so2_mo_g ', ctem_grd_mo%emit_so2_mo_g
    print *, 'smfuncveg_mo_g ', ctem_grd_mo%smfuncveg_mo_g
    print *, 'luc_emc_mo_g ', ctem_grd_mo%luc_emc_mo_g
    print *, 'lucltrin_mo_g ', ctem_grd_mo%lucltrin_mo_g
    print *, 'lucsocin_mo_g ', ctem_grd_mo%lucsocin_mo_g
    print *, 'burnfrac_mo_g ', ctem_grd_mo%burnfrac_mo_g
    print *, 'bterm_mo_g ', ctem_grd_mo%bterm_mo_g
    print *, 'lterm_mo_g ', ctem_grd_mo%lterm_mo_g
    print *, 'mterm_mo_g ', ctem_grd_mo%mterm_mo_g
    print *, 'ch4WetSpec_mo_g ', ctem_grd_mo%ch4WetSpec_mo_g
    print *, 'wetfdyn_mo_g ', ctem_grd_mo%wetfdyn_mo_g
    print *, 'wetfpres_mo_g ', ctem_grd_mo%wetfpres_mo_g
    print *, 'ch4WetDyn_mo_g ', ctem_grd_mo%ch4WetDyn_mo_g
    print *, 'ch4soills_mo_g ', ctem_grd_mo%ch4soills_mo_g
    print *, 'cProduct_mo_g ', ctem_grd_mo%cProduct_mo_g
    print *, 'nProduct_mo_g ', ctem_grd_mo%nProduct_mo_g
    print *, 'fProductDecomp_mo_g ', ctem_grd_mo%fProductDecomp_mo_g
    print *, 'litrmass_mo_g ', ctem_grd_mo%litrmass_mo_g
    print *, 'soilcmas_mo_g ', ctem_grd_mo%soilcmas_mo_g
    print *, 'litres_mo_g ', ctem_grd_mo%litres_mo_g
    print *, 'soilcres_mo_g ', ctem_grd_mo%soilcres_mo_g
    print *, 'leafns2s_mo_g ', ctem_grd_mo%leafns2s_mo_g
    print *, 'stemns2s_mo_g ', ctem_grd_mo%stemns2s_mo_g
    print *, 'rootns2s_mo_g ', ctem_grd_mo%rootns2s_mo_g
    print *, 're_alloc_s2l_mo_g ', ctem_grd_mo%re_alloc_s2l_mo_g
    print *, 're_alloc_r2l_mo_g ', ctem_grd_mo%re_alloc_r2l_mo_g
    print *, 're_alloc_sr2l_mo_g ', ctem_grd_mo%re_alloc_sr2l_mo_g
    print *, 'bnf_tot_mo_g ', ctem_grd_mo%bnf_tot_mo_g
    print *, 'bnf_free_mo_g ', ctem_grd_mo%bnf_free_mo_g
    print *, 'bnf_ant_mo_g ', ctem_grd_mo%bnf_ant_mo_g
    print *, 'bnf_nat_mo_g ', ctem_grd_mo%bnf_nat_mo_g
    print *, 'nstress_mo_g ', ctem_grd_mo%nstress_mo_g
    print *, 'nitrif_mo_g ', ctem_grd_mo%nitrif_mo_g
    print *, 'no_nit_mo_g ', ctem_grd_mo%no_nit_mo_g
    print *, 'no_denit_mo_g ', ctem_grd_mo%no_denit_mo_g
    print *, 'no_nitdenit_mo_g ', ctem_grd_mo%no_nitdenit_mo_g
    print *, 'n2o_nit_mo_g ', ctem_grd_mo%n2o_nit_mo_g
    print *, 'n2o_denit_mo_g ', ctem_grd_mo%n2o_denit_mo_g
    print *, 'n2o_nitdenit_mo_g ', ctem_grd_mo%n2o_nitdenit_mo_g
    print *, 'n2_denit_mo_g ', ctem_grd_mo%n2_denit_mo_g
    print *, 'nvol_mo_g ', ctem_grd_mo%nvol_mo_g
    print *, 'nleach_mo_g ', ctem_grd_mo%nleach_mo_g
    print *, 'appl_fert_mo_g ', ctem_grd_mo%appl_fert_mo_g
    print *, 'ndep_nh4_mo_g ', ctem_grd_mo%ndep_nh4_mo_g
    print *, 'ndep_no3_mo_g ', ctem_grd_mo%ndep_no3_mo_g
    print *, 'ndemand_wp_npp_mo_g ', ctem_grd_mo%ndemand_wp_npp_mo_g
    print *, 'nuptake_p_nh4_mo_g ', ctem_grd_mo%nuptake_p_nh4_mo_g
    print *, 'nuptake_p_no3_mo_g ', ctem_grd_mo%nuptake_p_no3_mo_g
    print *, 'nuptake_a_actl_nh4_mo_g ', ctem_grd_mo%nuptake_a_actl_nh4_mo_g
    print *, 'nuptake_a_actl_no3_mo_g ', ctem_grd_mo%nuptake_a_actl_no3_mo_g
    print *, 'nuptake_mo_g ', ctem_grd_mo%nuptake_mo_g
    print *, 'nleafns2s_mo_g ', ctem_grd_mo%nleafns2s_mo_g
    print *, 'nstemns2s_mo_g ', ctem_grd_mo%nstemns2s_mo_g
    print *, 'nrootns2s_mo_g ', ctem_grd_mo%nrootns2s_mo_g
    print *, 'nalloc_l_mo_g ', ctem_grd_mo%nalloc_l_mo_g
    print *, 'nalloc_s_mo_g ', ctem_grd_mo%nalloc_s_mo_g
    print *, 'nalloc_r_mo_g ', ctem_grd_mo%nalloc_r_mo_g
    print *, 'nresorped_s_mo_g ', ctem_grd_mo%nresorped_s_mo_g
    print *, 'nresorped_r_mo_g ', ctem_grd_mo%nresorped_r_mo_g
    print *, 'nre_alloc_s2l_mo_g ', ctem_grd_mo%nre_alloc_s2l_mo_g
    print *, 'nre_alloc_r2l_mo_g ', ctem_grd_mo%nre_alloc_r2l_mo_g
    print *, 'nlitr_l_mo_g ', ctem_grd_mo%nlitr_l_mo_g
    print *, 'nlitr_s_mo_g ', ctem_grd_mo%nlitr_s_mo_g
    print *, 'nlitr_r_mo_g ', ctem_grd_mo%nlitr_r_mo_g
    print *, 'nlitr_mo_g ', ctem_grd_mo%nlitr_mo_g
    print *, 'gl2bl_grass_nflux_mo_g ', ctem_grd_mo%gl2bl_grass_nflux_mo_g
    print *, 'c2n_l_mo_g ', ctem_grd_mo%c2n_l_mo_g
    print *, 'c2n_s_mo_g ', ctem_grd_mo%c2n_s_mo_g
    print *, 'c2n_r_mo_g ', ctem_grd_mo%c2n_r_mo_g
    print *, 'c2n_wp_mo_g ', ctem_grd_mo%c2n_wp_mo_g
    print *, 'c2n_litr_mo_g ', ctem_grd_mo%c2n_litr_mo_g
    print *, 'c2n_humus_mo_g ', ctem_grd_mo%c2n_humus_mo_g
    print *, 'nhumtrs_mo_g ', ctem_grd_mo%nhumtrs_mo_g
    print *, 'nmineral_litr_mo_g ', ctem_grd_mo%nmineral_litr_mo_g
    print *, 'nmineral_humus_mo_g ', ctem_grd_mo%nmineral_humus_mo_g
    print *, 'netnmineral_mo_g ', ctem_grd_mo%netnmineral_mo_g
    print *, 'nimmobil_nh4_mo_g ', ctem_grd_mo%nimmobil_nh4_mo_g
    print *, 'nimmobil_no3_mo_g ', ctem_grd_mo%nimmobil_no3_mo_g
    print *, 'fNnetland_mo_g ', ctem_grd_mo%fNnetland_mo_g

    print *, 'laimaxg_mo_t ', ctem_tile_mo%laimaxg_mo_t
    print *, 'gleafmas_mo_t ', ctem_tile_mo%gleafmas_mo_t
    print *, 'bleafmas_mo_t ', ctem_tile_mo%bleafmas_mo_t
    print *, 'gleafmas_NS_mo_t ', ctem_tile_mo%gleafmas_NS_mo_t
    print *, 'gleafmass_mo_t ', ctem_tile_mo%gleafmass_mo_t
    print *, 'stemmass_mo_t ', ctem_tile_mo%stemmass_mo_t
    print *, 'stemmass_NS_mo_t ', ctem_tile_mo%stemmass_NS_mo_t
    print *, 'stemmasss_mo_t ', ctem_tile_mo%stemmasss_mo_t
    print *, 'rootmass_mo_t ', ctem_tile_mo%rootmass_mo_t
    print *, 'rootmass_NS_mo_t ', ctem_tile_mo%rootmass_NS_mo_t
    print *, 'rootmasss_mo_t ', ctem_tile_mo%rootmasss_mo_t
    print *, 'litrfall_mo_t ', ctem_tile_mo%litrfall_mo_t
    print *, 'humiftrs_mo_t ', ctem_tile_mo%humiftrs_mo_t
    print *, 'tltrleaf_mo_t ', ctem_tile_mo%tltrleaf_mo_t
    print *, 'tltrstem_mo_t ', ctem_tile_mo%tltrstem_mo_t
    print *, 'tltrroot_mo_t ', ctem_tile_mo%tltrroot_mo_t
    print *, 'npp_mo_t ', ctem_tile_mo%npp_mo_t
    print *, 'gpp_mo_t ', ctem_tile_mo%gpp_mo_t
    print *, 'vcmax0_mo_t ', ctem_tile_mo%vcmax0_mo_t
    print *, 'vgbiomas_mo_t ', ctem_tile_mo%vgbiomas_mo_t
    print *, 'autores_mo_t ', ctem_tile_mo%autores_mo_t
    print *, 'soilres_mo_t ', ctem_tile_mo%soilres_mo_t
    print *, 'totcmass_mo_t ', ctem_tile_mo%totcmass_mo_t
    print *, 'nh4_mass_mo_t ', ctem_tile_mo%nh4_mass_mo_t
    print *, 'no3_mass_mo_t ', ctem_tile_mo%no3_mass_mo_t
    print *, 'ngleafmas_mo_t ', ctem_tile_mo%ngleafmas_mo_t
    print *, 'ngleafmas_NS_mo_t ', ctem_tile_mo%ngleafmas_NS_mo_t
    print *, 'ngleafmass_mo_t ', ctem_tile_mo%ngleafmass_mo_t
    print *, 'nbleafmas_mo_t ', ctem_tile_mo%nbleafmas_mo_t
    print *, 'nstemmass_mo_t ', ctem_tile_mo%nstemmass_mo_t
    print *, 'nstemmass_NS_mo_t ', ctem_tile_mo%nstemmass_NS_mo_t
    print *, 'nstemmasss_mo_t ', ctem_tile_mo%nstemmasss_mo_t
    print *, 'nrootmass_mo_t ', ctem_tile_mo%nrootmass_mo_t
    print *, 'nrootmass_NS_mo_t ', ctem_tile_mo%nrootmass_NS_mo_t
    print *, 'nrootmasss_mo_t ', ctem_tile_mo%nrootmasss_mo_t
    print *, 'nlitrmass_mo_t ', ctem_tile_mo%nlitrmass_mo_t
    print *, 'soilnmas_mo_t ', ctem_tile_mo%soilnmas_mo_t
    print *, 'nvgbiomas_mo_t ', ctem_tile_mo%nvgbiomas_mo_t
    print *, 'nep_mo_t ', ctem_tile_mo%nep_mo_t
    print *, 'hetrores_mo_t ', ctem_tile_mo%hetrores_mo_t
    print *, 'nbp_mo_t ', ctem_tile_mo%nbp_mo_t
    print *, 'emit_co2_mo_t ', ctem_tile_mo%emit_co2_mo_t
    print *, 'emit_co_mo_t ', ctem_tile_mo%emit_co_mo_t
    print *, 'emit_ch4_mo_t ', ctem_tile_mo%emit_ch4_mo_t
    print *, 'emit_nmhc_mo_t ', ctem_tile_mo%emit_nmhc_mo_t
    print *, 'emit_h2_mo_t ', ctem_tile_mo%emit_h2_mo_t
    print *, 'emit_nox_mo_t ', ctem_tile_mo%emit_nox_mo_t
    print *, 'emit_n2o_mo_t ', ctem_tile_mo%emit_n2o_mo_t
    print *, 'emit_pm25_mo_t ', ctem_tile_mo%emit_pm25_mo_t
    print *, 'emit_tpm_mo_t ', ctem_tile_mo%emit_tpm_mo_t
    print *, 'emit_tc_mo_t ', ctem_tile_mo%emit_tc_mo_t
    print *, 'emit_bc_mo_t ', ctem_tile_mo%emit_bc_mo_t
    print *, 'emit_oc_mo_t ', ctem_tile_mo%emit_oc_mo_t
    print *, 'emit_so2_mo_t ', ctem_tile_mo%emit_so2_mo_t
    print *, 'burnfrac_mo_t ', ctem_tile_mo%burnfrac_mo_t
    print *, 'smfuncveg_mo_t ', ctem_tile_mo%smfuncveg_mo_t
    print *, 'bterm_mo_t ', ctem_tile_mo%bterm_mo_t
    print *, 'luc_emc_mo_t ', ctem_tile_mo%luc_emc_mo_t
    print *, 'lterm_mo_t ', ctem_tile_mo%lterm_mo_t
    print *, 'lucsocin_mo_t ', ctem_tile_mo%lucsocin_mo_t
    print *, 'mterm_mo_t ', ctem_tile_mo%mterm_mo_t
    print *, 'lucltrin_mo_t ', ctem_tile_mo%lucltrin_mo_t
    print *, 'ch4WetSpec_mo_t ', ctem_tile_mo%ch4WetSpec_mo_t
    print *, 'wetfdyn_mo_t ', ctem_tile_mo%wetfdyn_mo_t
    print *, 'wetfpres_mo_t ', ctem_tile_mo%wetfpres_mo_t
    print *, 'ch4WetDyn_mo_t ', ctem_tile_mo%ch4WetDyn_mo_t
    print *, 'ch4soills_mo_t ', ctem_tile_mo%ch4soills_mo_t
    print *, 'wind_mo_t ', ctem_tile_mo%wind_mo_t
    print *, 'fProductDecomp_mo_t ', ctem_tile_mo%fProductDecomp_mo_t
    print *, 'litrmass_mo_t ', ctem_tile_mo%litrmass_mo_t
    print *, 'soilcmas_mo_t ', ctem_tile_mo%soilcmas_mo_t
    print *, 'litres_mo_t ', ctem_tile_mo%litres_mo_t
    print *, 'soilcres_mo_t ', ctem_tile_mo%soilcres_mo_t
    print *, 'leafns2s_mo_t ', ctem_tile_mo%leafns2s_mo_t
    print *, 'stemns2s_mo_t ', ctem_tile_mo%stemns2s_mo_t
    print *, 'rootns2s_mo_t ', ctem_tile_mo%rootns2s_mo_t
    print *, 're_alloc_s2l_mo_t ', ctem_tile_mo%re_alloc_s2l_mo_t
    print *, 're_alloc_r2l_mo_t ', ctem_tile_mo%re_alloc_r2l_mo_t
    print *, 're_alloc_sr2l_mo_t ', ctem_tile_mo%re_alloc_sr2l_mo_t
    print *, 'bnf_tot_mo_t ', ctem_tile_mo%bnf_tot_mo_t
    print *, 'bnf_free_mo_t ', ctem_tile_mo%bnf_free_mo_t
    print *, 'bnf_ant_mo_t ', ctem_tile_mo%bnf_ant_mo_t
    print *, 'bnf_nat_mo_t ', ctem_tile_mo%bnf_nat_mo_t
    print *, 'nstress_mo_t ', ctem_tile_mo%nstress_mo_t
    print *, 'nitrif_mo_t ', ctem_tile_mo%nitrif_mo_t
    print *, 'no_nit_mo_t ', ctem_tile_mo%no_nit_mo_t
    print *, 'no_denit_mo_t ', ctem_tile_mo%no_denit_mo_t
    print *, 'no_nitdenit_mo_t ', ctem_tile_mo%no_nitdenit_mo_t
    print *, 'n2o_nit_mo_t ', ctem_tile_mo%n2o_nit_mo_t
    print *, 'n2o_denit_mo_t ', ctem_tile_mo%n2o_denit_mo_t
    print *, 'n2o_nitdenit_mo_t ', ctem_tile_mo%n2o_nitdenit_mo_t
    print *, 'n2_denit_mo_t ', ctem_tile_mo%n2_denit_mo_t
    print *, 'nvol_mo_t ', ctem_tile_mo%nvol_mo_t
    print *, 'nleach_mo_t ', ctem_tile_mo%nleach_mo_t
    print *, 'appl_fert_mo_t ', ctem_tile_mo%appl_fert_mo_t
    print *, 'ndep_nh4_mo_t ', ctem_tile_mo%ndep_nh4_mo_t
    print *, 'ndep_no3_mo_t ', ctem_tile_mo%ndep_no3_mo_t
    print *, 'ndemand_wp_npp_mo_t ', ctem_tile_mo%ndemand_wp_npp_mo_t
    print *, 'nuptake_p_nh4_mo_t ', ctem_tile_mo%nuptake_p_nh4_mo_t
    print *, 'nuptake_p_no3_mo_t ', ctem_tile_mo%nuptake_p_no3_mo_t
    print *, 'nuptake_a_actl_nh4_mo_t ', ctem_tile_mo%nuptake_a_actl_nh4_mo_t
    print *, 'nuptake_a_actl_no3_mo_t ', ctem_tile_mo%nuptake_a_actl_no3_mo_t
    print *, 'nuptake_mo_t ', ctem_tile_mo%nuptake_mo_t
    print *, 'nleafns2s_mo_t ', ctem_tile_mo%nleafns2s_mo_t
    print *, 'nstemns2s_mo_t ', ctem_tile_mo%nstemns2s_mo_t
    print *, 'nrootns2s_mo_t ', ctem_tile_mo%nrootns2s_mo_t
    print *, 'nalloc_l_mo_t ', ctem_tile_mo%nalloc_l_mo_t
    print *, 'nalloc_s_mo_t ', ctem_tile_mo%nalloc_s_mo_t
    print *, 'nalloc_r_mo_t ', ctem_tile_mo%nalloc_r_mo_t
    print *, 'nresorped_s_mo_t ', ctem_tile_mo%nresorped_s_mo_t
    print *, 'nresorped_r_mo_t ', ctem_tile_mo%nresorped_r_mo_t
    print *, 'nre_alloc_s2l_mo_t ', ctem_tile_mo%nre_alloc_s2l_mo_t
    print *, 'nre_alloc_r2l_mo_t ', ctem_tile_mo%nre_alloc_r2l_mo_t
    print *, 'nlitr_l_mo_t ', ctem_tile_mo%nlitr_l_mo_t
    print *, 'nlitr_s_mo_t ', ctem_tile_mo%nlitr_s_mo_t
    print *, 'nlitr_r_mo_t ', ctem_tile_mo%nlitr_r_mo_t
    print *, 'nlitr_mo_t ', ctem_tile_mo%nlitr_mo_t
    print *, 'gl2bl_grass_nflux_mo_t ', ctem_tile_mo%gl2bl_grass_nflux_mo_t
    print *, 'c2n_l_mo_t ', ctem_tile_mo%c2n_l_mo_t
    print *, 'c2n_s_mo_t ', ctem_tile_mo%c2n_s_mo_t
    print *, 'c2n_r_mo_t ', ctem_tile_mo%c2n_r_mo_t
    print *, 'c2n_wp_mo_t ', ctem_tile_mo%c2n_wp_mo_t
    print *, 'c2n_litr_mo_t ', ctem_tile_mo%c2n_litr_mo_t
    print *, 'c2n_humus_mo_t ', ctem_tile_mo%c2n_humus_mo_t
    print *, 'nhumtrs_mo_t ', ctem_tile_mo%nhumtrs_mo_t
    print *, 'nmineral_litr_mo_t ', ctem_tile_mo%nmineral_litr_mo_t
    print *, 'nmineral_humus_mo_t ', ctem_tile_mo%nmineral_humus_mo_t
    print *, 'netnmineral_mo_t ', ctem_tile_mo%netnmineral_mo_t
    print *, 'nimmobil_nh4_mo_t ', ctem_tile_mo%nimmobil_nh4_mo_t
    print *, 'nimmobil_no3_mo_t ', ctem_tile_mo%nimmobil_no3_mo_t
    print *, 'fNnetland_mo_t ', ctem_tile_mo%fNnetland_mo_t

    print *, 'laimaxg_yr ', ctem_yr%laimaxg_yr
    print *, 'gleafmas_yr ', ctem_yr%gleafmas_yr
    print *, 'gleafmas_NS_yr ', ctem_yr%gleafmas_NS_yr
    print *, 'gleafmass_yr ', ctem_yr%gleafmass_yr
    print *, 'bleafmas_yr ', ctem_yr%bleafmas_yr
    print *, 'stemmass_yr ', ctem_yr%stemmass_yr
    print *, 'stemmass_NS_yr ', ctem_yr%stemmass_NS_yr
    print *, 'stemmasss_yr ', ctem_yr%stemmasss_yr
    print *, 'rootmass_yr ', ctem_yr%rootmass_yr
    print *, 'rootmass_NS_yr ', ctem_yr%rootmass_NS_yr
    print *, 'rootmasss_yr ', ctem_yr%rootmasss_yr
    print *, 'npp_yr ', ctem_yr%npp_yr
    print *, 'gpp_yr ', ctem_yr%gpp_yr
    print *, 'vcmax0_yr ', ctem_yr%vcmax0_yr
    print *, 'leafns2s_yr ', ctem_yr%leafns2s_yr
    print *, 'stemns2s_yr ', ctem_yr%stemns2s_yr
    print *, 'rootns2s_yr ', ctem_yr%rootns2s_yr
    print *, 're_alloc_s2l_yr ', ctem_yr%re_alloc_s2l_yr
    print *, 're_alloc_r2l_yr ', ctem_yr%re_alloc_r2l_yr
    print *, 're_alloc_sr2l_yr ', ctem_yr%re_alloc_sr2l_yr
    print *, 'vgbiomas_yr ', ctem_yr%vgbiomas_yr
    print *, 'autores_yr ', ctem_yr%autores_yr
    print *, 'rmrveg_yr ', ctem_yr%rmrveg_yr
    print *, 'totcmass_yr ', ctem_yr%totcmass_yr
    print *, 'nh4_mass_yr ', ctem_yr%nh4_mass_yr
    print *, 'no3_mass_yr ', ctem_yr%no3_mass_yr
    print *, 'ngleafmas_yr ', ctem_yr%ngleafmas_yr
    print *, 'ngleafmas_NS_yr ', ctem_yr%ngleafmas_NS_yr
    print *, 'ngleafmass_yr ', ctem_yr%ngleafmass_yr
    print *, 'nbleafmas_yr ', ctem_yr%nbleafmas_yr
    print *, 'nstemmass_yr ', ctem_yr%nstemmass_yr
    print *, 'nstemmass_NS_yr ', ctem_yr%nstemmass_NS_yr
    print *, 'nstemmasss_yr ', ctem_yr%nstemmasss_yr
    print *, 'nrootmass_yr ', ctem_yr%nrootmass_yr
    print *, 'nrootmass_NS_yr ', ctem_yr%nrootmass_NS_yr
    print *, 'nrootmasss_yr ', ctem_yr%nrootmasss_yr
    print *, 'nlitrmass_yr ', ctem_yr%nlitrmass_yr
    print *, 'soilnmas_yr ', ctem_yr%soilnmas_yr
    print *, 'nvgbiomas_yr ', ctem_yr%nvgbiomas_yr
    print *, 'nep_yr ', ctem_yr%nep_yr
    print *, 'litrfall_yr ', ctem_yr%litrfall_yr
    print *, 'hetrores_yr ', ctem_yr%hetrores_yr
    print *, 'nbp_yr ', ctem_yr%nbp_yr
    print *, 'emit_co2_yr ', ctem_yr%emit_co2_yr
    print *, 'emit_co_yr ', ctem_yr%emit_co_yr
    print *, 'emit_ch4_yr ', ctem_yr%emit_ch4_yr
    print *, 'emit_nmhc_yr ', ctem_yr%emit_nmhc_yr
    print *, 'emit_h2_yr ', ctem_yr%emit_h2_yr
    print *, 'emit_nox_yr ', ctem_yr%emit_nox_yr
    print *, 'emit_n2o_yr ', ctem_yr%emit_n2o_yr
    print *, 'emit_pm25_yr ', ctem_yr%emit_pm25_yr
    print *, 'emit_tpm_yr ', ctem_yr%emit_tpm_yr
    print *, 'emit_tc_yr ', ctem_yr%emit_tc_yr
    print *, 'emit_bc_yr ', ctem_yr%emit_bc_yr
    print *, 'emit_oc_yr ', ctem_yr%emit_oc_yr
    print *, 'emit_so2_yr ', ctem_yr%emit_so2_yr
    print *, 'bterm_yr ', ctem_yr%bterm_yr
    print *, 'mterm_yr ', ctem_yr%mterm_yr
    print *, 'burnfrac_yr ', ctem_yr%burnfrac_yr
    print *, 'smfuncveg_yr ', ctem_yr%smfuncveg_yr
    print *, 'veghght_yr ', ctem_yr%veghght_yr
    print *, 'litrmass_yr ', ctem_yr%litrmass_yr
    print *, 'soilcmas_yr ', ctem_yr%soilcmas_yr
    print *, 'litres_yr ', ctem_yr%litres_yr
    print *, 'soilcres_yr ', ctem_yr%soilcres_yr
    print *, 'bnf_tot_yr ', ctem_yr%bnf_tot_yr
    print *, 'bnf_free_yr ', ctem_yr%bnf_free_yr
    print *, 'bnf_ant_yr ', ctem_yr%bnf_ant_yr
    print *, 'bnf_nat_yr ', ctem_yr%bnf_nat_yr
    print *, 'nstress_yr ', ctem_yr%nstress_yr
    print *, 'nitrif_yr ', ctem_yr%nitrif_yr
    print *, 'no_nit_yr ', ctem_yr%no_nit_yr
    print *, 'no_denit_yr ', ctem_yr%no_denit_yr
    print *, 'no_nitdenit_yr ', ctem_yr%no_nitdenit_yr
    print *, 'n2o_nit_yr ', ctem_yr%n2o_nit_yr
    print *, 'n2o_denit_yr ', ctem_yr%n2o_denit_yr
    print *, 'n2o_nitdenit_yr ', ctem_yr%n2o_nitdenit_yr
    print *, 'n2_denit_yr ', ctem_yr%n2_denit_yr
    print *, 'nvol_yr ', ctem_yr%nvol_yr
    print *, 'nleach_yr ', ctem_yr%nleach_yr
    print *, 'appl_fert_yr ', ctem_yr%appl_fert_yr
    print *, 'ndep_nh4_yr ', ctem_yr%ndep_nh4_yr
    print *, 'ndep_no3_yr ', ctem_yr%ndep_no3_yr
    print *, 'ndemand_wp_npp_yr ', ctem_yr%ndemand_wp_npp_yr
    print *, 'nuptake_p_nh4_yr ', ctem_yr%nuptake_p_nh4_yr
    print *, 'nuptake_p_no3_yr ', ctem_yr%nuptake_p_no3_yr
    print *, 'nuptake_a_actl_nh4_yr ', ctem_yr%nuptake_a_actl_nh4_yr
    print *, 'nuptake_a_actl_no3_yr ', ctem_yr%nuptake_a_actl_no3_yr
    print *, 'nuptake_yr ', ctem_yr%nuptake_yr
    print *, 'nleafns2s_yr ', ctem_yr%nleafns2s_yr
    print *, 'nstemns2s_yr ', ctem_yr%nstemns2s_yr
    print *, 'nrootns2s_yr ', ctem_yr%nrootns2s_yr
    print *, 'nalloc_l_yr ', ctem_yr%nalloc_l_yr
    print *, 'nalloc_s_yr ', ctem_yr%nalloc_s_yr
    print *, 'nalloc_r_yr ', ctem_yr%nalloc_r_yr
    print *, 'nresorped_s_yr ', ctem_yr%nresorped_s_yr
    print *, 'nresorped_r_yr ', ctem_yr%nresorped_r_yr
    print *, 'nre_alloc_s2l_yr ', ctem_yr%nre_alloc_s2l_yr
    print *, 'nre_alloc_r2l_yr ', ctem_yr%nre_alloc_r2l_yr
    print *, 'nlitr_l_yr ', ctem_yr%nlitr_l_yr
    print *, 'nlitr_s_yr ', ctem_yr%nlitr_s_yr
    print *, 'nlitr_r_yr ', ctem_yr%nlitr_r_yr
    print *, 'nlitr_yr ', ctem_yr%nlitr_yr
    print *, 'gl2bl_grass_nflux_yr ', ctem_yr%gl2bl_grass_nflux_yr
    print *, 'c2n_l_yr ', ctem_yr%c2n_l_yr
    print *, 'c2n_s_yr ', ctem_yr%c2n_s_yr
    print *, 'c2n_r_yr ', ctem_yr%c2n_r_yr
    print *, 'c2n_wp_yr ', ctem_yr%c2n_wp_yr
    print *, 'c2n_litr_yr ', ctem_yr%c2n_litr_yr
    print *, 'c2n_humus_yr ', ctem_yr%c2n_humus_yr
    print *, 'nhumtrs_yr ', ctem_yr%nhumtrs_yr
    print *, 'nmineral_litr_yr ', ctem_yr%nmineral_litr_yr
    print *, 'nmineral_humus_yr ', ctem_yr%nmineral_humus_yr
    print *, 'netnmineral_yr ', ctem_yr%netnmineral_yr
    print *, 'nimmobil_nh4_yr ', ctem_yr%nimmobil_nh4_yr
    print *, 'nimmobil_no3_yr ', ctem_yr%nimmobil_no3_yr
    print *, 'fNnetland_yr ', ctem_yr%fNnetland_yr

    print *, 'n2o_nitdenit_yr_g ', ctem_grd_yr%n2o_nitdenit_yr_g
    print *, 'n2_denit_yr_g ', ctem_grd_yr%n2_denit_yr_g
    print *, 'nvol_yr_g ', ctem_grd_yr%nvol_yr_g
    print *, 'nleach_yr_g ', ctem_grd_yr%nleach_yr_g
    print *, 'appl_fert_yr_g ', ctem_grd_yr%appl_fert_yr_g
    print *, 'ndep_nh4_yr_g ', ctem_grd_yr%ndep_nh4_yr_g
    print *, 'ndep_no3_yr_g ', ctem_grd_yr%ndep_no3_yr_g
    print *, 'ndemand_wp_npp_yr_g ', ctem_grd_yr%ndemand_wp_npp_yr_g
    print *, 'nuptake_p_nh4_yr_g ', ctem_grd_yr%nuptake_p_nh4_yr_g
    print *, 'nuptake_p_no3_yr_g ', ctem_grd_yr%nuptake_p_no3_yr_g
    print *, 'nuptake_a_actl_nh4_yr_g ', ctem_grd_yr%nuptake_a_actl_nh4_yr_g
    print *, 'nuptake_a_actl_no3_yr_g ', ctem_grd_yr%nuptake_a_actl_no3_yr_g
    print *, 'nuptake_yr_g ', ctem_grd_yr%nuptake_yr_g
    print *, 'nleafns2s_yr_g ', ctem_grd_yr%nleafns2s_yr_g
    print *, 'nstemns2s_yr_g ', ctem_grd_yr%nstemns2s_yr_g
    print *, 'nrootns2s_yr_g ', ctem_grd_yr%nrootns2s_yr_g
    print *, 'nalloc_l_yr_g ', ctem_grd_yr%nalloc_l_yr_g
    print *, 'nalloc_s_yr_g ', ctem_grd_yr%nalloc_s_yr_g
    print *, 'nalloc_r_yr_g ', ctem_grd_yr%nalloc_r_yr_g
    print *, 'nresorped_s_yr_g ', ctem_grd_yr%nresorped_s_yr_g
    print *, 'nresorped_r_yr_g ', ctem_grd_yr%nresorped_r_yr_g
    print *, 'nre_alloc_s2l_yr_g ', ctem_grd_yr%nre_alloc_s2l_yr_g
    print *, 'nre_alloc_r2l_yr_g ', ctem_grd_yr%nre_alloc_r2l_yr_g
    print *, 'nlitr_l_yr_g ', ctem_grd_yr%nlitr_l_yr_g
    print *, 'nlitr_s_yr_g ', ctem_grd_yr%nlitr_s_yr_g
    print *, 'nlitr_r_yr_g ', ctem_grd_yr%nlitr_r_yr_g
    print *, 'nlitr_yr_g ', ctem_grd_yr%nlitr_yr_g
    print *, 'gl2bl_grass_nflux_yr_g ', ctem_grd_yr%gl2bl_grass_nflux_yr_g
    print *, 'c2n_l_yr_g ', ctem_grd_yr%c2n_l_yr_g
    print *, 'c2n_s_yr_g ', ctem_grd_yr%c2n_s_yr_g
    print *, 'c2n_r_yr_g ', ctem_grd_yr%c2n_r_yr_g
    print *, 'c2n_wp_yr_g ', ctem_grd_yr%c2n_wp_yr_g
    print *, 'c2n_litr_yr_g ', ctem_grd_yr%c2n_litr_yr_g
    print *, 'c2n_humus_yr_g ', ctem_grd_yr%c2n_humus_yr_g
    print *, 'nhumtrs_yr_g ', ctem_grd_yr%nhumtrs_yr_g
    print *, 'nmineral_litr_yr_g ', ctem_grd_yr%nmineral_litr_yr_g
    print *, 'nmineral_humus_yr_g ', ctem_grd_yr%nmineral_humus_yr_g
    print *, 'netnmineral_yr_g ', ctem_grd_yr%netnmineral_yr_g
    print *, 'nimmobil_nh4_yr_g ', ctem_grd_yr%nimmobil_nh4_yr_g
    print *, 'nimmobil_no3_yr_g ', ctem_grd_yr%nimmobil_no3_yr_g
    print *, 'fNnetland_yr_g ', ctem_grd_yr%fNnetland_yr_g

    print *, 'laimaxg_yr_t ', ctem_tile_yr%laimaxg_yr_t
    print *, 'gleafmas_yr_t ', ctem_tile_yr%gleafmas_yr_t
    print *, 'gleafmas_NS_yr_t ', ctem_tile_yr%gleafmas_NS_yr_t
    print *, 'gleafmass_yr_t ', ctem_tile_yr%gleafmass_yr_t
    print *, 'bleafmas_yr_t ', ctem_tile_yr%bleafmas_yr_t
    print *, 'stemmass_yr_t ', ctem_tile_yr%stemmass_yr_t
    print *, 'stemmass_NS_yr_t ', ctem_tile_yr%stemmass_NS_yr_t
    print *, 'stemmasss_yr_t ', ctem_tile_yr%stemmasss_yr_t
    print *, 'rootmass_yr_t ', ctem_tile_yr%rootmass_yr_t
    print *, 'rootmass_NS_yr_t ', ctem_tile_yr%rootmass_NS_yr_t
    print *, 'rootmasss_yr_t ', ctem_tile_yr%rootmasss_yr_t
    print *, 'npp_yr_t ', ctem_tile_yr%npp_yr_t
    print *, 'gpp_yr_t ', ctem_tile_yr%gpp_yr_t
    print *, 'vcmax0_yr_t ', ctem_tile_yr%vcmax0_yr_t
    print *, 'leafns2s_yr_t ', ctem_tile_yr%leafns2s_yr_t
    print *, 'stemns2s_yr_t ', ctem_tile_yr%stemns2s_yr_t
    print *, 'rootns2s_yr_t ', ctem_tile_yr%rootns2s_yr_t
    print *, 're_alloc_s2l_yr_t ', ctem_tile_yr%re_alloc_s2l_yr_t
    print *, 're_alloc_r2l_yr_t ', ctem_tile_yr%re_alloc_r2l_yr_t
    print *, 're_alloc_sr2l_yr_t ', ctem_tile_yr%re_alloc_sr2l_yr_t
    print *, 'vgbiomas_yr_t ', ctem_tile_yr%vgbiomas_yr_t
    print *, 'autores_yr_t ', ctem_tile_yr%autores_yr_t
    print *, 'rmrveg_yr_t ', ctem_tile_yr%rmrveg_yr_t
    print *, 'totcmass_yr_t ', ctem_tile_yr%totcmass_yr_t
    print *, 'nh4_mass_yr_t ', ctem_tile_yr%nh4_mass_yr_t
    print *, 'no3_mass_yr_t ', ctem_tile_yr%no3_mass_yr_t
    print *, 'ngleafmas_yr_t ', ctem_tile_yr%ngleafmas_yr_t
    print *, 'ngleafmas_NS_yr_t ', ctem_tile_yr%ngleafmas_NS_yr_t
    print *, 'ngleafmass_yr_t ', ctem_tile_yr%ngleafmass_yr_t
    print *, 'nbleafmas_yr_t ', ctem_tile_yr%nbleafmas_yr_t
    print *, 'nstemmass_yr_t ', ctem_tile_yr%nstemmass_yr_t
    print *, 'nstemmass_NS_yr_t ', ctem_tile_yr%nstemmass_NS_yr_t
    print *, 'nstemmasss_yr_t ', ctem_tile_yr%nstemmasss_yr_t
    print *, 'nrootmass_yr_t ', ctem_tile_yr%nrootmass_yr_t
    print *, 'nrootmass_NS_yr_t ', ctem_tile_yr%nrootmass_NS_yr_t
    print *, 'nrootmasss_yr_t ', ctem_tile_yr%nrootmasss_yr_t
    print *, 'nlitrmass_yr_t ', ctem_tile_yr%nlitrmass_yr_t
    print *, 'soilnmas_yr_t ', ctem_tile_yr%soilnmas_yr_t
    print *, 'nvgbiomas_yr_t ', ctem_tile_yr%nvgbiomas_yr_t
    print *, 'nep_yr_t ', ctem_tile_yr%nep_yr_t
    print *, 'litrfall_yr_t ', ctem_tile_yr%litrfall_yr_t
    print *, 'hetrores_yr_t ', ctem_tile_yr%hetrores_yr_t
    print *, 'nbp_yr_t ', ctem_tile_yr%nbp_yr_t
    print *, 'emit_co2_yr_t ', ctem_tile_yr%emit_co2_yr_t
    print *, 'emit_co_yr_t ', ctem_tile_yr%emit_co_yr_t
    print *, 'emit_ch4_yr_t ', ctem_tile_yr%emit_ch4_yr_t
    print *, 'emit_nmhc_yr_t ', ctem_tile_yr%emit_nmhc_yr_t
    print *, 'emit_h2_yr_t ', ctem_tile_yr%emit_h2_yr_t
    print *, 'emit_nox_yr_t ', ctem_tile_yr%emit_nox_yr_t
    print *, 'emit_n2o_yr_t ', ctem_tile_yr%emit_n2o_yr_t
    print *, 'emit_pm25_yr_t ', ctem_tile_yr%emit_pm25_yr_t
    print *, 'emit_tpm_yr_t ', ctem_tile_yr%emit_tpm_yr_t
    print *, 'emit_tc_yr_t ', ctem_tile_yr%emit_tc_yr_t
    print *, 'emit_bc_yr_t ', ctem_tile_yr%emit_bc_yr_t
    print *, 'emit_oc_yr_t ', ctem_tile_yr%emit_oc_yr_t
    print *, 'emit_so2_yr_t ', ctem_tile_yr%emit_so2_yr_t
    print *, 'burnfrac_yr_t ', ctem_tile_yr%burnfrac_yr_t
    print *, 'smfuncveg_yr_t ', ctem_tile_yr%smfuncveg_yr_t
    print *, 'bterm_yr_t ', ctem_tile_yr%bterm_yr_t
    print *, 'luc_emc_yr_t ', ctem_tile_yr%luc_emc_yr_t
    print *, 'lterm_yr_t ', ctem_tile_yr%lterm_yr_t
    print *, 'lucsocin_yr_t ', ctem_tile_yr%lucsocin_yr_t
    print *, 'mterm_yr_t ', ctem_tile_yr%mterm_yr_t
    print *, 'lucltrin_yr_t ', ctem_tile_yr%lucltrin_yr_t
    print *, 'ch4WetSpec_yr_t ', ctem_tile_yr%ch4WetSpec_yr_t
    print *, 'wetfdyn_yr_t ', ctem_tile_yr%wetfdyn_yr_t
    print *, 'ch4WetDyn_yr_t ', ctem_tile_yr%ch4WetDyn_yr_t
    print *, 'ch4soills_yr_t ', ctem_tile_yr%ch4soills_yr_t
    print *, 'veghght_yr_t ', ctem_tile_yr%veghght_yr_t
    print *, 'peatdep_yr_t ', ctem_tile_yr%peatdep_yr_t
    print *, 'peatSoilC_yr_t ', ctem_tile_yr%peatSoilC_yr_t
    print *, 'fProductDecomp_yr_t ', ctem_tile_yr%fProductDecomp_yr_t
    print *, 'litrmass_yr_t ', ctem_tile_yr%litrmass_yr_t
    print *, 'soilcmas_yr_t ', ctem_tile_yr%soilcmas_yr_t
    print *, 'litres_yr_t ', ctem_tile_yr%litres_yr_t
    print *, 'soilcres_yr_t ', ctem_tile_yr%soilcres_yr_t
    print *, 'bnf_tot_yr_t ', ctem_tile_yr%bnf_tot_yr_t
    print *, 'bnf_free_yr_t ', ctem_tile_yr%bnf_free_yr_t
    print *, 'bnf_ant_yr_t ', ctem_tile_yr%bnf_ant_yr_t
    print *, 'bnf_nat_yr_t ', ctem_tile_yr%bnf_nat_yr_t
    print *, 'nstress_yr_t ', ctem_tile_yr%nstress_yr_t
    print *, 'nitrif_yr_t ', ctem_tile_yr%nitrif_yr_t
    print *, 'no_nit_yr_t ', ctem_tile_yr%no_nit_yr_t
    print *, 'no_denit_yr_t ', ctem_tile_yr%no_denit_yr_t
    print *, 'no_nitdenit_yr_t ', ctem_tile_yr%no_nitdenit_yr_t
    print *, 'n2o_nit_yr_t ', ctem_tile_yr%n2o_nit_yr_t
    print *, 'n2o_denit_yr_t ', ctem_tile_yr%n2o_denit_yr_t
    print *, 'n2o_nitdenit_yr_t ', ctem_tile_yr%n2o_nitdenit_yr_t
    print *, 'n2_denit_yr_t ', ctem_tile_yr%n2_denit_yr_t
    print *, 'nvol_yr_t ', ctem_tile_yr%nvol_yr_t
    print *, 'nleach_yr_t ', ctem_tile_yr%nleach_yr_t
    print *, 'appl_fert_yr_t ', ctem_tile_yr%appl_fert_yr_t
    print *, 'ndep_nh4_yr_t ', ctem_tile_yr%ndep_nh4_yr_t
    print *, 'ndep_no3_yr_t ', ctem_tile_yr%ndep_no3_yr_t
    print *, 'ndemand_wp_npp_yr_t ', ctem_tile_yr%ndemand_wp_npp_yr_t
    print *, 'nuptake_p_nh4_yr_t ', ctem_tile_yr%nuptake_p_nh4_yr_t
    print *, 'nuptake_p_no3_yr_t ', ctem_tile_yr%nuptake_p_no3_yr_t
    print *, 'nuptake_a_actl_nh4_yr_t ', ctem_tile_yr%nuptake_a_actl_nh4_yr_t
    print *, 'nuptake_a_actl_no3_yr_t ', ctem_tile_yr%nuptake_a_actl_no3_yr_t
    print *, 'nuptake_yr_t ', ctem_tile_yr%nuptake_yr_t
    print *, 'nleafns2s_yr_t ', ctem_tile_yr%nleafns2s_yr_t
    print *, 'nstemns2s_yr_t ', ctem_tile_yr%nstemns2s_yr_t
    print *, 'nrootns2s_yr_t ', ctem_tile_yr%nrootns2s_yr_t
    print *, 'nalloc_l_yr_t ', ctem_tile_yr%nalloc_l_yr_t
    print *, 'nalloc_s_yr_t ', ctem_tile_yr%nalloc_s_yr_t
    print *, 'nalloc_r_yr_t ', ctem_tile_yr%nalloc_r_yr_t
    print *, 'nresorped_s_yr_t ', ctem_tile_yr%nresorped_s_yr_t
    print *, 'nresorped_r_yr_t ', ctem_tile_yr%nresorped_r_yr_t
    print *, 'nre_alloc_s2l_yr_t ', ctem_tile_yr%nre_alloc_s2l_yr_t
    print *, 'nre_alloc_r2l_yr_t ', ctem_tile_yr%nre_alloc_r2l_yr_t
    print *, 'nlitr_l_yr_t ', ctem_tile_yr%nlitr_l_yr_t
    print *, 'nlitr_s_yr_t ', ctem_tile_yr%nlitr_s_yr_t
    print *, 'nlitr_r_yr_t ', ctem_tile_yr%nlitr_r_yr_t
    print *, 'nlitr_yr_t ', ctem_tile_yr%nlitr_yr_t
    print *, 'gl2bl_grass_nflux_yr_t ', ctem_tile_yr%gl2bl_grass_nflux_yr_t
    print *, 'c2n_l_yr_t ', ctem_tile_yr%c2n_l_yr_t
    print *, 'c2n_s_yr_t ', ctem_tile_yr%c2n_s_yr_t
    print *, 'c2n_r_yr_t ', ctem_tile_yr%c2n_r_yr_t
    print *, 'c2n_wp_yr_t ', ctem_tile_yr%c2n_wp_yr_t
    print *, 'c2n_litr_yr_t ', ctem_tile_yr%c2n_litr_yr_t
    print *, 'c2n_humus_yr_t ', ctem_tile_yr%c2n_humus_yr_t
    print *, 'nhumtrs_yr_t ', ctem_tile_yr%nhumtrs_yr_t
    print *, 'nmineral_litr_yr_t ', ctem_tile_yr%nmineral_litr_yr_t
    print *, 'nmineral_humus_yr_t ', ctem_tile_yr%nmineral_humus_yr_t
    print *, 'netnmineral_yr_t ', ctem_tile_yr%netnmineral_yr_t
    print *, 'nimmobil_nh4_yr_t ', ctem_tile_yr%nimmobil_nh4_yr_t
    print *, 'nimmobil_no3_yr_t ', ctem_tile_yr%nimmobil_no3_yr_t
    print *, 'fNnetland_yr_t ', ctem_tile_yr%fNnetland_yr_t
    print *, 'end ctem outputs dump'

  end subroutine ctemOutputsDump
  !! @}
  !=================================================================================

  !> \namespace ctemDiagnosticVars
  !> Contains the biogeochemistry-related variable type structures.
  !! 1. ctem_mo - CTEM's variables monthly averaged (per pft)
  !! 2. ctem_grd_mo - CTEM's grid average monthly values
  !! 3. ctem_tile_mo - CTEM's variables per tile monthly values
  !! 4. ctem_yr - CTEM's average annual values (per PFT)
  !! 5. ctem_grd_yr - CTEM's grid average annual values
  !! 6. ctem_tile_yr - CTEM's variables per tile annual values
  !
end module ctemOutputVars
