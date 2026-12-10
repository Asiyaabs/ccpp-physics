!> \file GFS_surface_composites_post.F90
!!  Contains code related to generating composites for all GFS surface schemes.

module GFS_surface_composites_post

   use machine, only: kind_phys

   ! For consistent calculations of composite surface properties
   use sfc_diff, only: stability

   ! Water tracers: isotope surface flux over open water and sea ice
   use water_tracers_config, only: wtr_kind_bulk, wtr_species_h2o
   use water_tracers_utils,  only: wtr_alpha, wtr_alpha_cg, wtr_proc_cond_liq, wtr_proc_dep_ice
   use water_isotopes,       only: wiso_kmol

   implicit none

   private

   public GFS_surface_composites_post_run

   real(kind=kind_phys), parameter :: zero = 0.0_kind_phys, one = 1.0_kind_phys, &
                                      half = 0.5_kind_phys, qmin = 1.0e-8_kind_phys

contains

!> \section arg_table_GFS_surface_composites_post_run Argument Table
!! \htmlinclude GFS_surface_composites_post_run.html
!!
   subroutine GFS_surface_composites_post_run (                                                                                   &
      im, kice, km, rd, rvrdm1, cplflx, cplwav2atm, cpl_fire, frac_grid, flag_cice, thsfc_loc, islmsk, dry, wet, icy,             &
      use_cdeps_data, mask_dat, wind, t1, q1, prsl1, landfrac, lakefrac, oceanfrac, zorl, zorlo, zorll, zorli, garea, frac_ice,   &
      cd, cd_wat, cd_lnd, cd_ice, cdq, cdq_wat, cdq_lnd, cdq_ice, rb, rb_wat, rb_lnd, rb_ice, stress, stress_wat, stress_lnd,     &
      stress_ice, ffmm, ffmm_wat, ffmm_lnd, ffmm_ice, ffhh, ffhh_wat, ffhh_lnd, ffhh_ice, uustar, uustar_wat, uustar_lnd,         &
      uustar_ice, fm10, fm10_wat, fm10_lnd, fm10_ice, fh2, fh2_wat, fh2_lnd, fh2_ice, tsurf_wat, tsurf_lnd, tsurf_ice,            &
      cmm, cmm_wat, cmm_lnd, cmm_ice, chh, chh_wat, chh_lnd, chh_ice, gflx, gflx_wat, gflx_lnd, gflx_ice, ep1d, ep1d_wat,         &
      ep1d_lnd, ep1d_ice, weasd, weasd_lnd, weasd_ice, snowd, snowd_lnd, snowd_ice, tprcp, tprcp_wat,                             &
      tprcp_lnd, tprcp_ice, evap, evap_wat, evap_lnd, evap_ice, hflx, hflx_wat, hflx_lnd, hflx_ice, hflx_fire, evap_fire,         &
      qss, qss_wat, qss_lnd, qss_ice, tsfc, tsfco, tsfcl, tsfc_wat, tisfc, hice, cice, tiice,                                     &
      sigmaf, zvfun, lheatstrg, h0facu, h0facs, hflxq, hffac, stc, lkm, iopt_lake, iopt_lake_clm, use_lake_model,                                                               &
      grav, prsik1, prslk1, prslki, z1, ztmax_wat, ztmax_lnd, ztmax_ice, huge, tagging, wtr_frac_lnd,  &
      wtr_nset, wtr_idx, wtr_species, wtr_kind, wtr_bulk, wtr_tag_frac, wtr_ocn_r, qgrs, wtr_frac_wat, wtr_evap_wat,  &
      errmsg, errflg)

      implicit none

      integer,                              intent(in) :: im, kice, km, lkm, iopt_lake, iopt_lake_clm
      logical,                              intent(in) :: cplflx, frac_grid, cplwav2atm, frac_ice, cpl_fire
      logical,                              intent(in) :: lheatstrg, use_cdeps_data
      logical, dimension(:),                intent(in) :: flag_cice, dry, icy
      logical, dimension(:),                intent(in) :: wet
      integer, dimension(:),                intent(in) :: islmsk, use_lake_model
      real(kind=kind_phys), dimension(:),   intent(in) :: wind, t1, q1, prsl1, landfrac, lakefrac, oceanfrac,                   &
        cd_wat, cd_lnd, cd_ice, cdq_wat, cdq_lnd, cdq_ice, rb_wat, rb_lnd, rb_ice, stress_wat,                                  &
        stress_lnd, stress_ice, ffmm_wat, ffmm_lnd, ffmm_ice, ffhh_wat, ffhh_lnd, ffhh_ice, uustar_wat, uustar_lnd, uustar_ice, &
        fm10_wat, fm10_lnd, fm10_ice, fh2_wat, fh2_lnd, fh2_ice, tsurf_wat, tsurf_lnd, tsurf_ice, cmm_wat, cmm_lnd, cmm_ice,    &
        chh_wat, chh_lnd, chh_ice, gflx_wat, gflx_lnd, gflx_ice, ep1d_wat, ep1d_lnd, ep1d_ice, weasd_lnd, weasd_ice,            &
        snowd_lnd, snowd_ice, tprcp_wat, tprcp_lnd, tprcp_ice, evap_wat, evap_lnd, evap_ice, hflx_wat, hflx_lnd,                &
        hflx_ice, qss_wat, qss_lnd, qss_ice, tsfc_wat, zorlo, zorll, zorli, garea

      real(kind=kind_phys), dimension(:),   intent(in), optional :: hflx_fire, evap_fire, mask_dat
      real(kind=kind_phys), dimension(:),   intent(inout) :: zorl, cd, cdq, rb, stress, ffmm, ffhh, uustar, fm10,               &
        fh2, cmm, chh, gflx, ep1d, weasd, snowd, tprcp, evap, hflx, qss, tsfc, tsfco, tsfcl, tisfc

      real(kind=kind_phys), dimension(:),   intent(inout) :: hice, cice
      real(kind=kind_phys), dimension(:),   intent(inout) :: sigmaf, zvfun, hflxq, hffac
      real(kind=kind_phys),                 intent(in   ) :: h0facu, h0facs
!     real(kind=kind_phys),                 intent(in   ) :: min_seaice
      real(kind=kind_phys),                 intent(in   ) :: rd, rvrdm1, huge

      real(kind=kind_phys), dimension(:,:), intent(in   ) :: tiice
      real(kind=kind_phys), dimension(:,:), intent(inout) :: stc

      ! Additional data needed for calling "stability"
      logical,                              intent(in   ) :: thsfc_loc
      real(kind=kind_phys),                 intent(in   ) :: grav
      real(kind=kind_phys), dimension(:),   intent(in   ) :: prsik1, prslk1, prslki, z1
      real(kind=kind_phys), dimension(:),   intent(in   ) :: ztmax_wat, ztmax_lnd, ztmax_ice

      ! Water tracers: weight of the land flux in the composite evap
      logical,                              intent(in   ) :: tagging
      real(kind=kind_phys), dimension(:),   intent(inout) :: wtr_frac_lnd
      ! Water tracers: isotope sets' flux over open water (Craig-Gordon) and sea ice, and its weight
      integer,                              intent(in   ) :: wtr_nset
      integer,              dimension(:,:), intent(in   ) :: wtr_idx
      integer,              dimension(:),   intent(in   ) :: wtr_species, wtr_kind, wtr_bulk
      real(kind=kind_phys),                 intent(in   ) :: wtr_tag_frac
      real(kind=kind_phys), dimension(:),   intent(in   ) :: wtr_ocn_r
      real(kind=kind_phys), dimension(:,:,:), intent(in ) :: qgrs
      real(kind=kind_phys), dimension(:),   intent(inout) :: wtr_frac_wat
      real(kind=kind_phys), dimension(:,:), intent(inout) :: wtr_evap_wat

      character(len=*), intent(out) :: errmsg
      integer,          intent(out) :: errflg

      ! Local variables
      integer :: i, k
      real(kind=kind_phys) :: txl, txi, txo, wfrac, q0, rho
      ! For calling "stability"
      real(kind=kind_phys) :: tsurf, virtfac, tv1, thv1, tvs, z0max, ztmax
      real(kind=kind_phys) :: lnzorll, lnzorli, lnzorlo
!
      real(kind=kind_phys) :: tem1, tem2, gdx
      ! water tracers
      real(kind=kind_phys) :: wcice(im)
      real(kind=kind_phys) :: wo, wi, wq0, wrho, wh, wakin, wrv, wrb, wflo, wfli, walp
      integer              :: n, nb
      real(kind=kind_phys), parameter :: z0lo=0.1, z0up=1.0
!

      ! Initialize CCPP error handling variables
      errmsg = ''
      errflg = 0

      ! --- water tracers: sea-ice fraction as used by the compositing below
      if (tagging) wcice(:) = cice(1:im)

      ! --- generate ocean/land/ice composites

       fractional_grid: if (frac_grid) then

        do i=1, im

          ! Three-way composites (fields from sfc_diff)
          txl   = landfrac(i)            ! land fraction
          wfrac = one - txl              ! ocean fraction
          txi   = cice(i) * wfrac        ! txi = ice fraction wrt whole cell
          txo   = max(zero, wfrac-txi)   ! txo = open water fraction

         !gflx(i)   = txl*gflx_lnd(i)  + txi*gflx_ice(i)  + txo*gflx_wat(i)
          ep1d(i)   = txl*ep1d_lnd(i)  + txi*ep1d_ice(i)  + txo*ep1d_wat(i)
          weasd(i)  = txl*weasd_lnd(i) + txi*weasd_ice(i)
          snowd(i)  = txl*snowd_lnd(i) + txi*snowd_ice(i)
         !tprcp(i)  = txl*tprcp_lnd(i) + txi*tprcp_ice(i) + txo*tprcp_wat(i)
!
          sigmaf(i) = txl*sigmaf(i)

          evap(i)   = txl*evap_lnd(i)  + txi*evap_ice(i)  + txo*evap_wat(i)
          hflx(i)   = txl*hflx_lnd(i)  + txi*hflx_ice(i)  + txo*hflx_wat(i)
          qss(i)    = txl*qss_lnd(i)   + txi*qss_ice(i)   + txo*qss_wat(i)
          gflx(i)   = txl*gflx_lnd(i)  + txi*gflx_ice(i)  + txo*gflx_wat(i)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!         Call stability for consistent surface properties. Currently this comes from !
!         the GFS surface layere scheme (sfc_diff), regardless of the actual surface  !
!         layer parameterization being used - to be extended in the future            !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

          tsfc(i)   = ( txl * cdq_lnd(i) * tsfcl(i)                             &
                      + txi * cdq_ice(i) * tisfc(i)                             & ! DH* Ben had tsurf_ice(i), but GFS_surface_composites_post_run uses tice instead
                      + txo * cdq_wat(i) * tsfc_wat(i))                         &
                      / (txl * cdq_lnd(i) + txi * cdq_ice(i) + txo * cdq_wat(i) )
          tsurf     = ( txl * cdq_lnd(i) * tsurf_lnd(i)                         &
                      + txi * cdq_ice(i) * tsurf_ice(i)                         &
                      + txo * cdq_wat(i) * tsurf_wat(i))                        &
                      / (txl * cdq_lnd(i) + txi * cdq_ice(i) + txo * cdq_wat(i) )

          q0 = max( q1(i), qmin )
          virtfac = one + rvrdm1 * q0

          tv1 = t1(i) * virtfac ! Virtual temperature in middle of lowest layer
          if(thsfc_loc) then ! Use local potential temperature
            thv1 = t1(i) * prslki(i) * virtfac  ! Theta-v at lowest level
            tvs  = half * (tsfc(i)+tsurf) * virtfac
          else ! Use potential temperature referenced to 1000 hPa
            thv1 = t1(i) / prslk1(i) * virtfac  ! Theta-v at lowest level
            tvs  = half * (tsfc(i)+tsurf)/prsik1(i) * virtfac
          endif

          lnzorll = zero ; lnzorli = zero ; lnzorlo = zero
          if (zorll(i) /= huge) then
            lnzorll = log(zorll(i))
          endif
          if (zorli(i) /= huge) then
            lnzorli = log(zorli(i))
          endif
          if (zorlo(i) /= huge) then
            lnzorlo = log(zorlo(i))
          endif
          zorl(i) = exp(txl*lnzorll + txi*lnzorli + txo*lnzorlo)
 !        zorl(i) = exp(txl*log(zorll(i)) + txi*log(zorli(i)) + txo*log(zorlo(i)))
          z0max   = 0.01_kind_phys * zorl(i)
          ztmax   = exp(txl*log(ztmax_lnd(i)) + txi*log(ztmax_ice(i)) + txo*log(ztmax_wat(i)))

          ! Only actually need to call "stability" if multiple surface types exist...
          if(txl == one) then ! 100% land
            rb(i)     = rb_lnd(i)
            ffmm(i)   = ffmm_lnd(i)
            ffhh(i)   = ffhh_lnd(i)
            fm10(i)   = fm10_lnd(i)
            fh2(i)    = fh2_lnd(i)
            cd(i)     = cd_lnd(i)
            cdq(i)    = cdq_lnd(i)
            stress(i) = stress_lnd(i)
            uustar(i) = uustar_lnd(i)
          elseif(txo == one) then ! 100% open water
            rb(i)     = rb_wat(i)
            ffmm(i)   = ffmm_wat(i)
            ffhh(i)   = ffhh_wat(i)
            fm10(i)   = fm10_wat(i)
            fh2(i)    = fh2_wat(i)
            cd(i)     = cd_wat(i)
            cdq(i)    = cdq_wat(i)
            stress(i) = stress_wat(i)
            uustar(i) = uustar_wat(i)
          elseif(txi == one) then ! 100% ice
            rb(i)     = rb_ice(i)
            ffmm(i)   = ffmm_ice(i)
            ffhh(i)   = ffhh_ice(i)
            fm10(i)   = fm10_ice(i)
            fh2(i)    = fh2_ice(i)
            cd(i)     = cd_ice(i)
            cdq(i)    = cdq_ice(i)
            stress(i) = stress_ice(i)
            uustar(i) = uustar_ice(i)
          else ! Mix of multiple surface types (land, water, and/or ice)
!
! re-compute zvfun with composite surface roughness & green vegetation fraction
!
            tem1 = (z0max - z0lo) / (z0up - z0lo)
            tem1 = min(max(tem1, zero), one)
            tem2 = max(sigmaf(i), 0.1)
            zvfun(i) = sqrt(tem1 * tem2)
            gdx = sqrt(garea(i))
!
! re-compute variables for canopy heat storage parameterization with the updated zvfun
!      in the fractional grid
!
            hflxq(i) = hflx(i)
            hffac(i) = 1.0
            if (lheatstrg) then
              if(hflx(i) > 0.) then
                hffac(i) = h0facu * zvfun(i)
              else
                hffac(i) = h0facs * zvfun(i)
              endif
              hffac(i) = 1. + hffac(i)
              hflxq(i) = hflx(i) / hffac(i)
            endif
!
            call stability(z1(i), zvfun(i), gdx, tv1, thv1, wind(i),                & ! inputs
                           z0max, ztmax, tvs, grav, thsfc_loc,                      & ! inputs
                           rb(i), ffmm(i), ffhh(i), fm10(i), fh2(i), cd(i), cdq(i), & ! outputs
                           stress(i), uustar(i))
          endif ! Checking to see if point is one or multiple surface types

          ! BWG, 2021/02/25: cmm=cd*wind, chh=cdq*wind, so use composite cd, cdq
          rho       = prsl1(i) / (rd*tv1)
          cmm(i)    =      cd(i)*wind(i)  !txl*cmm_lnd(i)    + txi*cmm_ice(i)    + txo*cmm_wat(i)
          chh(i)    = rho*cdq(i)*wind(i)  !txl*chh_lnd(i)    + txi*chh_ice(i)    + txo*chh_wat(i)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

          if (dry(i)) then
          elseif (wet(i)) then
            tsfcl(i) = tsfc_wat(i)       ! over water
          else
            tsfcl(i) = tisfc(i)           ! over ice
          endif
          if (wet(i)) then
            tsfco(i) = tsfc_wat(i)       ! over lake or ocean when uncoupled
          elseif (icy(i)) then
            tsfco(i) = tisfc(i)           ! over lake or ocean ice when uncoupled
          else
            tsfco(i) = tsfcl(i)       ! over land
          endif
          if (icy(i)) then
            !tisfc(i) = tisfc(i)           ! over lake or ocean ice when uncoupled
          elseif (wet(i)) then
            !don't overwrite surface skin temperature over ice when using CDEPS inline over the mask
            if (use_cdeps_data) then
              if (mask_dat(i) <= 0.0) then
                tisfc(i) = tsfc_wat(i)       ! over lake or ocean when uncoupled
              endif
            else
              tisfc(i) = tsfc_wat(i)       ! over lake or ocean when uncoupled
            endif
          else
            tisfc(i) = tsfcl(i)       ! over land
          endif
                                                  ! for coupled model ocean will replace this
!         endif

!         if (.not. flag_cice(i)) then
!           if (islmsk(i) == 2) then              ! return updated lake ice thickness & concentration to global array
!             tisfc(i) = tice(i)
!           else                                  ! this would be over open ocean or land (no ice fraction)
!             hice(i)  = zero
!             cice(i)  = zero
!             tisfc(i) = tsfc(i)
!           endif
!         endif
          
          if (.not. icy(i)) then
            !don't overwrite sea ice thickness/fraction when using CDEPS inline over the mask
            if (use_cdeps_data) then
              if (mask_dat(i) <= 0.0) then
                hice(i)  = zero
                cice(i)  = zero
              endif
            else
              hice(i)  = zero
              cice(i)  = zero
            endif
          endif
        enddo

      else ! not fractional grid

        do i=1,im

          if (use_lake_model(i)>0) then
            if(frac_ice .and. icy(i)) then
              call composite_icy(iopt_lake==iopt_lake_clm)
              call composite_wet_and_icy
            else
              call composite_wet
            endif
          else if (islmsk(i) == 1) then
          !-- land
            call composite_land
            if (cpl_fire) then
              hflx(i)   = hflx(i) + hflx_fire(i)
              evap(i)   = evap(i) + evap_fire(i)
            endif
          elseif (islmsk(i) == 0) then
          !-- water
            call composite_wet
          else ! islmsk(i) == 2
          !-- ice
            call composite_icy(.false.)
            call composite_wet_and_icy
          endif
        enddo

      endif fractional_grid

      ! --- compositing done

      ! --- water tracers: evap = wtr_frac_lnd*evap_lnd + the other surfaces (as composited above)
      if (tagging) then
        do i = 1, im
          wtr_frac_lnd(i) = zero
          if (frac_grid) then
            if (dry(i)) wtr_frac_lnd(i) = landfrac(i)
          else if (use_lake_model(i) <= 0 .and. islmsk(i) == 1) then
            wtr_frac_lnd(i) = one
          end if
        end do

        ! --- water tracers, isotope sets: flux of the open-water and sea-ice part of evap.
        ! Weights wo, wi as in the compositing above (wcice: cice before it). wtr_evap_wat is the
        ! flux per unit of that part, wtr_frac_wat its weight (as wtr_evap_lnd, wtr_frac_lnd).
        ! Open water: Craig-Gordon with the ocean ratio wtr_ocn_r, the skin temperature and
        ! humidity of sfc_nst, the lowest-layer vapour ratio of the species' bulk set and the
        ! wind-dependent kinetic factor (Merlivat & Jouzel 1979). Sea ice: sublimation without
        ! fractionation, at the ocean ratio. Tags: upward parts at the bulk set's ratio (all of
        ! the surface evaporation). Dew and frost: every set at its own lowest-layer ratio x alpha
        ! (liquid / ice by the air temperature, as the dew path in satmedmfvdifq).
        ! H2O sets are not filled (satmedmfvdifq gives them evap, unchanged).
        do i = 1, im
          wo = zero ; wi = zero
          if (frac_grid) then
            wi = wcice(i) * (one - landfrac(i))
            wo = max(zero, one - landfrac(i) - wi)
          else if (use_lake_model(i) > 0) then
            if (frac_ice .and. icy(i)) then
              wi = wcice(i) ; wo = one - wcice(i)
            else
              wo = one
            end if
          else if (islmsk(i) == 0) then
            wo = one
          else if (islmsk(i) == 2) then
            wi = wcice(i) ; wo = one - wcice(i)
          end if
          wtr_frac_wat(i) = wo + wi
          if (wo + wi <= zero) cycle
          wq0  = max(q1(i), qmin)
          wrho = prsl1(i) / (rd*t1(i)*(one + rvrdm1*wq0))
          wh   = zero
          if (qss_wat(i) > zero) wh = wq0 / qss_wat(i)
          do n = 1, wtr_nset
            if (wtr_species(n) == wtr_species_h2o) cycle
            nb = n
            if (wtr_kind(n) /= wtr_kind_bulk) nb = wtr_bulk(n)
            wrv = zero ; wrb = zero
            if (q1(i) > zero) then
              wrv = qgrs(i,1,wtr_idx(n,1))  / q1(i)
              wrb = qgrs(i,1,wtr_idx(nb,1)) / q1(i)
            end if
            if (t1(i) >= 273.15_kind_phys) then
              walp = wtr_alpha(wtr_species(n), wtr_proc_cond_liq, t1(i))
            else
              walp = wtr_alpha(wtr_species(n), wtr_proc_dep_ice, t1(i))
            end if
            ! open water
            if (evap_wat(i) > zero) then
              wakin = wiso_kmol(wtr_species(n), wrho, z1(i), max(uustar_wat(i), 0.01_kind_phys))
              wflo  = evap_wat(i) * wtr_ocn_r(n) * wtr_alpha_cg(wtr_species(n), tsfc_wat(i), wh,  &
                      wtr_ocn_r(n), wrb, zero, akin=wakin)
              if (wtr_kind(n) /= wtr_kind_bulk) wflo = wflo * wtr_tag_frac
            else
              wflo  = evap_wat(i) * wrv * walp
            end if
            ! sea ice
            if (evap_ice(i) > zero) then
              wfli = evap_ice(i) * wtr_ocn_r(n)
              if (wtr_kind(n) /= wtr_kind_bulk) wfli = wfli * wtr_tag_frac
            else
              wfli = evap_ice(i) * wrv * walp
            end if
            wtr_evap_wat(i,n) = (wo*wflo + wi*wfli) / (wo + wi)
          end do
        end do
      end if

   contains

     subroutine composite_land
            implicit none
            zorl(i)   = zorll(i)
            cd(i)     = cd_lnd(i)
            cdq(i)    = cdq_lnd(i)
            rb(i)     = rb_lnd(i)
            stress(i) = stress_lnd(i)
            ffmm(i)   = ffmm_lnd(i)
            ffhh(i)   = ffhh_lnd(i)
            uustar(i) = uustar_lnd(i)
            fm10(i)   = fm10_lnd(i)
            fh2(i)    = fh2_lnd(i)
            tsfc(i)   = tsfcl(i)
            tsfco(i)  = tsfc(i)
            tisfc(i)  = tsfc(i)
            cmm(i)    = cmm_lnd(i)
            chh(i)    = chh_lnd(i)
            gflx(i)   = gflx_lnd(i)
            ep1d(i)   = ep1d_lnd(i)
            weasd(i)  = weasd_lnd(i)
            snowd(i)  = snowd_lnd(i)
            evap(i)   = evap_lnd(i)
            hflx(i)   = hflx_lnd(i)
            qss(i)    = qss_lnd(i)
            hice(i)   = zero
            cice(i)   = zero
     end subroutine composite_land

     subroutine composite_wet
            implicit none
            zorl(i)   = zorlo(i)
            cd(i)     = cd_wat(i)
            cdq(i)    = cdq_wat(i)
            rb(i)     = rb_wat(i)
            stress(i) = stress_wat(i)
            ffmm(i)   = ffmm_wat(i)
            ffhh(i)   = ffhh_wat(i)
            uustar(i) = uustar_wat(i)
            fm10(i)   = fm10_wat(i)
            fh2(i)    = fh2_wat(i)
            tsfco(i)  = tsfc_wat(i) ! over lake (and ocean when uncoupled)
            tsfc(i)   = tsfco(i)
            tsfcl(i)  = tsfc(i)
            !don't overwrite surface skin temperature over ice when using CDEPS inline over the mask
            if (use_cdeps_data) then
              if (mask_dat(i) <= 0.0) then
                tisfc(i)  = tsfc(i)
              endif
            else
              tisfc(i)  = tsfc(i)
            endif
            cmm(i)    = cmm_wat(i)
            chh(i)    = chh_wat(i)
            gflx(i)   = gflx_wat(i)
            ep1d(i)   = ep1d_wat(i)
            weasd(i)  = zero
            snowd(i)  = zero
            evap(i)   = evap_wat(i)
            hflx(i)   = hflx_wat(i)
            qss(i)    = qss_wat(i)
            !don't overwrite sea ice thickness/fraction when using CDEPS inline over the mask
            if (use_cdeps_data) then
              if (mask_dat(i) <= 0.0) then
                hice(i)  = zero
                cice(i)  = zero
              endif
            else
              hice(i)  = zero
              cice(i)  = zero
            endif
     end subroutine composite_wet

     subroutine composite_icy(is_clm)
            implicit none
            logical, intent(in) :: is_clm
            zorl(i)   = zorli(i)
            cd(i)     = cd_ice(i)
            cdq(i)    = cdq_ice(i)
            rb(i)     = rb_ice(i)
            ffmm(i)   = ffmm_ice(i)
            ffhh(i)   = ffhh_ice(i)
            uustar(i) = uustar_ice(i)
            fm10(i)   = fm10_ice(i)
            fh2(i)    = fh2_ice(i)
            stress(i) = stress_ice(i)
            cmm(i)    = cmm_ice(i)
            chh(i)    = chh_ice(i)
            gflx(i)   = gflx_ice(i)
            ep1d(i)   = ep1d_ice(i)
            if(is_clm) then
              weasd(i)  = weasd_ice(i)
              snowd(i)  = snowd_ice(i)
            else
              weasd(i)  = weasd_ice(i) * cice(i)
              snowd(i)  = snowd_ice(i) * cice(i)
            endif
            qss(i)    = qss_ice(i)
            evap(i)   = evap_ice(i)
            hflx(i)   = hflx_ice(i)
     end subroutine composite_icy

     subroutine composite_wet_and_icy
            implicit none
            txi = cice(i)
            txo = one - txi
            evap(i)   = txi * evap_ice(i)   + txo * evap_wat(i)
            hflx(i)   = txi * hflx_ice(i)   + txo * hflx_wat(i)
            tsfc(i)   = txi * tisfc(i)      + txo * tsfc_wat(i)
            stress(i) = txi * stress_ice(i) + txo * stress_wat(i)
            qss(i)    = txi * qss_ice(i)    + txo * qss_wat(i)
            ep1d(i)   = txi * ep1d_ice(i)   + txo * ep1d_wat(i)

            lnzorli = zero ; lnzorlo = zero
            if (zorli(i) /= huge) then
              lnzorli = log(zorli(i))
            endif
            if (zorlo(i) /= huge) then
              lnzorlo = log(zorlo(i))
            endif
            zorl(i) = exp(txi*lnzorli + txo*lnzorlo)
!           zorl(i)   = exp(txi*log(zorli(i)) + txo*log(zorlo(i)))
!
            if (wet(i)) then
              tsfco(i) = tsfc_wat(i)
            else
              tsfco(i) = tsfc(i)
            endif
            tsfcl(i)  = tsfc(i)
            do k=1,min(kice,km) ! store tiice in stc to reduce output in the nonfrac grid case
              stc(i,k) = tiice(i,k)
            enddo
     end subroutine composite_wet_and_icy

   end subroutine GFS_surface_composites_post_run

end module GFS_surface_composites_post
