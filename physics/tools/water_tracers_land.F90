!> \file water_tracers_land.F90
!! Water tracers (tagging, isotopes) in the land water stores of Noah-MP.
!!
!! Plain Fortran module (no CCPP metadata), called from noahmpdrv after Noah-MP has run, once
!! per land point and water tracer set. Noah-MP itself is not changed: the tracer step is built
!! from the model stores before and after the step and the water fluxes Noah-MP returns.
!!
!! Stores (mm of water), top to bottom, as in Noah-MP's own water balance check (errwat):
!!   1        canopy water (liquid + ice)
!!   2        snow pack (all layers, ice + liquid; or the bulk snow when there are no layers)
!!   3..n-1   soil layers 1..nsoil (total water, liquid + ice)
!!   n        aquifer (wa)
!!
!! One step (wtr_lnd_step), with the same rules as in the atmosphere:
!!  - water moving down from store to store (throughfall, drip, melt, infiltration, drainage,
!!    recharge) is not tracked process by process: the flux between two stores is rebuilt from
!!    the model mass budget, top down, and carries the ratio of the water above (one net move
!!    per interface, no fractionation; like wtr_sediment). Upward fluxes (capillary rise from
!!    the aquifer, etc.) carry the ratio of the store below.
!!  - every flux to or from the air is its own wtr_transfer call with an alpha:
!!      canopy evaporation        canopy store        alpha 1 (intercepted water evaporates fully)
!!      transpiration             soil layers, by     alpha 1 (no fractionation at the roots;
!!                                root uptake share   leaf water at steady state)
!!      bare-soil evaporation     top soil layer      Craig-Gordon (wtr_alpha_cg)
!!      snow sublimation          snow pack           alpha 1 (layer by layer, as iCESM)
!!      dew / frost               from the air        lowest-layer vapour ratio x alpha_l / alpha_i
!!  - surface runoff leaves with the water reaching the soil (rain, melt) first, then with the
!!    top-layer water; baseflow leaves the aquifer.
!! For H2O sets every alpha is 1, so a bulk set equal to the model stores stays equal to them.
module water_tracers_land

  use machine,             only: kind_phys
  use water_tracers_utils, only: wtr_transfer

  implicit none
  private

  public :: wtr_lnd_step, wtr_lnd_nflx, wtr_lnd_nkin_soil
  public :: wtr_lflx_can, wtr_lflx_tran, wtr_lflx_soil, wtr_lflx_snow, wtr_lflx_dew, &
            wtr_lflx_runoff, wtr_lflx_prcp

  !> Tracer fluxes of the land step (mm s-1 = kg m-2 s-1)
  integer, parameter :: wtr_lnd_nflx    = 7
  integer, parameter :: wtr_lflx_can    = 1  !< canopy evaporation (up, from the canopy store)
  integer, parameter :: wtr_lflx_tran   = 2  !< transpiration (up, from the soil layers)
  integer, parameter :: wtr_lflx_soil   = 3  !< bare-soil evaporation (up, from soil layer 1)
  integer, parameter :: wtr_lflx_snow   = 4  !< snow sublimation (up, from the snow pack)
  integer, parameter :: wtr_lflx_dew    = 5  !< dew and frost (down, into canopy, snow, soil)
  integer, parameter :: wtr_lflx_runoff = 6  !< surface runoff + baseflow + drainage below the aquifer
  integer, parameter :: wtr_lflx_prcp   = 7  !< precipitation reaching the land

  !> Kinetic exponent n of bare-soil evaporation, (1-k) = (D_i/D)^n (Mathieu & Bariac 1996)
  real(kind_phys), parameter :: wtr_lnd_nkin_soil = 0.67_kind_phys

contains

  !> One time step of one tracer set in the land stores of one point.
  pure subroutine wtr_lnd_step(n, dt, w0, w1, prcp, rprc, ecan, etran, edir, runsrf, runsub, &
                               wroot, rdew_can, rdew_snow, rdew_soil, a_soil, rdef, trc, flx)
    integer,         intent(in)    :: n          !< number of stores (nsoil + 3)
    real(kind_phys), intent(in)    :: dt         !< time step (s)
    real(kind_phys), intent(in)    :: w0(n)      !< model water of each store before the step (mm)
    real(kind_phys), intent(in)    :: w1(n)      !< model water of each store after the step (mm)
    real(kind_phys), intent(in)    :: prcp       !< model precipitation reaching the land (mm s-1)
    real(kind_phys), intent(in)    :: rprc       !< tracer/model ratio of that precipitation
    real(kind_phys), intent(in)    :: ecan       !< canopy evaporation (mm s-1, < 0: dew/frost on leaves)
    real(kind_phys), intent(in)    :: etran      !< transpiration (mm s-1)
    real(kind_phys), intent(in)    :: edir       !< ground evaporation incl. snow sublimation (mm s-1, < 0: dew/frost)
    real(kind_phys), intent(in)    :: runsrf     !< surface runoff (mm s-1)
    real(kind_phys), intent(in)    :: runsub     !< baseflow (mm s-1)
    real(kind_phys), intent(in)    :: wroot(n-3) !< share of the transpiration taken from each soil layer (sum 1)
    real(kind_phys), intent(in)    :: rdew_can   !< tracer/model ratio of dew/frost on the canopy
    real(kind_phys), intent(in)    :: rdew_snow  !< tracer/model ratio of frost on the snow pack
    real(kind_phys), intent(in)    :: rdew_soil  !< tracer/model ratio of dew on bare soil
    real(kind_phys), intent(in)    :: a_soil     !< alpha of bare-soil evaporation (wtr_alpha_cg)
    real(kind_phys), intent(in)    :: rdef       !< ratio of water the model creates, if the stores hold none
    real(kind_phys), intent(inout) :: trc(n)     !< tracer in each store (mm)
    real(kind_phys), intent(out)   :: flx(wtr_lnd_nflx) !< tracer fluxes (mm s-1)

    real(kind_phys) :: lo(n), ga(n), f(0:n), q(n), t(n), rdew(n)
    real(kind_phys) :: qin, tin, tmp, snsub, seva, dewg, rr, rf, rd, sw
    integer :: c

    flx = 0.0_kind_phys
    if (dt <= 0.0_kind_phys) return

    ! ratio of water the model creates (no store to take it from): the land column ratio
    sw = sum(w0, mask = w0 > 0.0_kind_phys)
    if (sw > 0.0_kind_phys) then
      rd = sum(trc, mask = w0 > 0.0_kind_phys) / sw
    else
      rd = rdef
    end if

    ! ground evaporation split as in Noah-MP (water): sublimation from the snow pack first, the
    ! rest from the top soil layer; dew/frost onto the snow pack if there is snow, else the soil
    snsub = 0.0_kind_phys
    seva  = 0.0_kind_phys
    dewg  = 0.0_kind_phys
    if (edir > 0.0_kind_phys) then
      if (w0(2) > 0.0_kind_phys) snsub = min(edir, w0(2)/dt)
      seva = edir - snsub
    else
      dewg = -edir
    end if

    ! losses (lo) and gains from the air (ga) of each store over the step (mm)
    lo = 0.0_kind_phys
    ga = 0.0_kind_phys
    rdew = 0.0_kind_phys
    lo(1) = max(ecan, 0.0_kind_phys)*dt
    ga(1) = max(-ecan, 0.0_kind_phys)*dt
    rdew(1) = rdew_can
    lo(2) = snsub*dt
    lo(3) = (seva + runsrf)*dt
    if (w0(2) > 0.0_kind_phys) then
      ga(2) = dewg*dt
      rdew(2) = rdew_snow
    else
      ga(3) = dewg*dt
      rdew(3) = rdew_soil
    end if
    do c = 3, n-1
      lo(c) = lo(c) + etran*wroot(c-2)*dt
    end do
    lo(n) = lo(n) + runsub*dt

    ! flux out of the bottom of each store (> 0 down), from the model mass budget, top down;
    ! f(n) leaves below the aquifer (> 0) or is water the model creates there (< 0)
    f(0) = prcp*dt
    do c = 1, n
      f(c) = f(c-1) + w0(c) - w1(c) - lo(c) + ga(c)
    end do

    q = w0
    t = trc

    ! upward fluxes between stores, at the ratio of the store below at the start of the step
    do c = 1, n-1
      if (f(c) < 0.0_kind_phys) then
        tmp = 0.0_kind_phys
        call wtr_transfer(q(c+1), t(c+1), -f(c), tmp, rdef=rd)
        q(c+1) = q(c+1) + f(c)
        q(c)   = q(c)   - f(c)
        t(c)   = t(c)   + tmp
      end if
    end do

    ! top down: inflow from above, gains from the air, losses to the air, outflow below
    qin = f(0)
    tin = f(0)*rprc
    flx(wtr_lflx_prcp) = tin
    do c = 1, n
      if (c == 3) then
        ! surface runoff: first the water reaching the soil, then the top-layer water
        rf = min(runsrf*dt, max(qin, 0.0_kind_phys))
        call wtr_transfer(qin, tin, rf, flx(wtr_lflx_runoff))
        qin = qin - rf
        rr  = runsrf*dt - rf
      end if
      if (qin > 0.0_kind_phys) then
        q(c) = q(c) + qin
        t(c) = t(c) + tin
      end if
      if (ga(c) > 0.0_kind_phys) then
        q(c) = q(c) + ga(c)
        t(c) = t(c) + ga(c)*rdew(c)
        flx(wtr_lflx_dew) = flx(wtr_lflx_dew) + ga(c)*rdew(c)
      end if

      if (c == 1) then
        call wtr_transfer(q(c), t(c), lo(1), flx(wtr_lflx_can), rdef=rd)
        q(c) = q(c) - lo(1)
      else if (c == 2) then
        call wtr_transfer(q(c), t(c), lo(2), flx(wtr_lflx_snow), rdef=rd)
        q(c) = q(c) - lo(2)
      end if
      if (c == 3) then
        call wtr_transfer(q(c), t(c), rr, flx(wtr_lflx_runoff), rdef=rd)
        q(c) = q(c) - rr
        call wtr_transfer(q(c), t(c), seva*dt, flx(wtr_lflx_soil), a_soil, rdef=rd)
        q(c) = q(c) - seva*dt
      end if
      if (c >= 3 .and. c <= n-1) then
        call wtr_transfer(q(c), t(c), etran*wroot(c-2)*dt, flx(wtr_lflx_tran), rdef=rd)
        q(c) = q(c) - etran*wroot(c-2)*dt
      end if
      if (c == n) then
        call wtr_transfer(q(c), t(c), runsub*dt, flx(wtr_lflx_runoff), rdef=rd)
        q(c) = q(c) - runsub*dt
      end if

      if (f(c) > 0.0_kind_phys) then
        tin = 0.0_kind_phys
        call wtr_transfer(q(c), t(c), f(c), tin, rdef=rd)
        q(c) = q(c) - f(c)
        qin  = f(c)
        if (c == n) flx(wtr_lflx_runoff) = flx(wtr_lflx_runoff) + tin
      else
        qin = 0.0_kind_phys
        tin = 0.0_kind_phys
        if (c == n) t(c) = t(c) - f(c)*rd
      end if
      trc(c) = t(c)
    end do

    flx = flx/dt
  end subroutine wtr_lnd_step

end module water_tracers_land
