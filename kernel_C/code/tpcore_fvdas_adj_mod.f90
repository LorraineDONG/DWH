! $Id: tpcore_fvdas_adj_mod.f90 $
!------------------------------------------------------------------------------
!                  Harvard University Atmospheric Chemistry Modeling Group    !
!------------------------------------------------------------------------------
!BOP
!
! !MODULE: Tpcore_FvDas_Adj_Mod
!
! !DESCRIPTION: True discrete adjoint ("真离散转置") of the TPCORE FVDAS
!  transport operator (Tpcore_FvDas), replacing the reverse-wind pseudo-adjoint.
!
!  SCOPE OF THIS VERSION (Phase 2, forward-tape q_adv route):
!    - Horizontal E-W  (Xtp)      : IORD=1 (1st-order upwind) exact transpose.
!    - Horizontal N-S  (Ytp)      : JORD=1 (1st-order upwind) exact transpose.
!    - Cross terms (Calc_Advec_Cross_Terms / Xadv_Dao2 / Yadv_Dao2, iad=2):
!                                  2nd-order advective form, LINEAR, exact
!                                  transpose (coefficients frozen from ua/va).
!    - Vertical (Fzppm)           : FULL PPM transpose with FROZEN limiter
!                                  (Fzppm_Adj_PPM, lmt=0 = KORD=1/3 default).
!                                  q_adv (the pre-Fzppm forward tracer) is
!                                  read from the forward tape Qadv_Tape_Mod
!                                  (tracers 44/45 = CO2/CO2ff) and recomputed
!                                  inside the driver from it + [B]-[E].
!    - Polar averaging (Average_Const_Poles): exact transpose (forward copy +
!                                  Average_Const_Poles_Adj).
!
!  DEFERRED (TODO): Xtp IORD>1 (PPM/Fxppm/Xmist), Ytp JORD>1 (PPM/Fyppm/Ymist),
!  Fzppm lmt=1,2 (klmt=1,2) and klmt=4 (Huynh) limiter branches, Qckxyz (FILL)
!  negative mass fixer, and the Qckxyz/FILL path in the driver (assumed
!  FILL=.false.).
!
!  DESIGN: self-contained module.  It USEs nothing from Tpcore_FvDas_Mod
!  (whose setup routines are PRIVATE).  It carries FAITHFUL COPIES of the
!  setup routines + module SAVE data it needs.  The adjoint driver recomputes
!  frozen coefficients (delp1/delp2/pu/cx/cy/ua/va/wz/jn/js/geofac) identically
!  to the forward, from the FORWARD (un-negated) winds / mass fluxes.
!
!  IMPORTANT: the caller MUST call Init_Tpcore_Adj once (same clat/dt/ae as
!  the forward Init_Tpcore) before the first Tpcore_FvDas_Adj call.
!
!  NOTE ON UNITS / SIGN: transport is driven entirely by the mass fluxes
!  XMASS/YMASS (and derived wz).  The wind args u/v are VESTIGIAL (declared
!  but never used in the forward FVDAS).  The adjoint therefore uses the
!  FORWARD (un-negated) XMASS/YMASS.
!
! !INTERFACE:
!
MODULE Tpcore_FvDas_Adj_Mod
!
! !USES:
!
  USE Qadv_Tape_Mod
!
  IMPLICIT NONE
  PRIVATE
!
! !PUBLIC MEMBER FUNCTIONS:
!
  PUBLIC :: Init_Tpcore_Adj
  PUBLIC :: Exit_Tpcore_Adj
  PUBLIC :: Tpcore_FvDas_Adj
!
! !PRIVATE MODULE SAVE DATA (faithful copies from Tpcore_FvDas_Mod):
!
  REAL*8, ALLOCATABLE, SAVE :: cosp(:)
  REAL*8, ALLOCATABLE, SAVE :: cose(:)
  REAL*8, ALLOCATABLE, SAVE :: gw(:)
  REAL*8, ALLOCATABLE, SAVE :: dtdx5(:)
  REAL*8, ALLOCATABLE, SAVE :: dtdy5(:)
  REAL*8, ALLOCATABLE, SAVE :: DLAT(:)

CONTAINS

!------------------------------------------------------------------------------
  SUBROUTINE Init_Tpcore_Adj( IM, JM, KM, JFIRST, JLAST, NG, MG, dt, ae, clat )
!
#   include "CMN_GCTM"
!
    INTEGER, INTENT(IN)  :: IM, JM, KM, NG, MG
    REAL*8,  INTENT(IN)  :: dt, ae
    REAL*8,  INTENT(IN)  :: clat(JM)
    INTEGER, INTENT(OUT) :: JFIRST, JLAST
!
    REAL*8  :: elat(jm+1)
    REAL*8  :: sine(jm+1)
    REAL*8  :: SINE_25(jm+1)
    REAL*8  :: dlon
    INTEGER :: i, j

    jfirst = 1
    jlast  = jm

    IF ( ALLOCATED( cosp   ) ) DEALLOCATE( cosp   )
    IF ( ALLOCATED( cose   ) ) DEALLOCATE( cose   )
    IF ( ALLOCATED( gw     ) ) DEALLOCATE( gw     )
    IF ( ALLOCATED( dtdx5  ) ) DEALLOCATE( dtdx5  )
    IF ( ALLOCATED( dtdy5  ) ) DEALLOCATE( dtdy5  )
    IF ( ALLOCATED( DLAT   ) ) DEALLOCATE( DLAT   )

    ALLOCATE( cosp  ( JM ) )
    ALLOCATE( cose  ( JM ) )
    ALLOCATE( gw    ( JM ) )
    ALLOCATE( dtdx5 ( JM ) )
    ALLOCATE( dtdy5 ( JM ) )
    ALLOCATE( DLAT  ( JM ) )

    dlon = 2.d0 * PI / DBLE( IM )

    elat(1)    = -0.5d0*PI
    sine(1)    = -1.0d0
    SINE_25(1) = -1.0d0
    cose(1)    =  0.0d0

    do j = 2, jm
       elat(j)    = 0.5d0*(clat(j-1) + clat(j))
       sine(j)    = SIN( elat(j) )
       SINE_25(j) = SIN( clat(j) )
       cose(j)    = COS( elat(j) )
    enddo

    elat(jm+1)    = 0.5d0*PI
    sine(jm+1)    = 1.0d0
    SINE_25(jm+1) = 1.0d0

    dlat(1) = 2.d0*(elat(2) - elat(1))
    do j = 2, jm-1
       dlat(j) = elat(j+1) - elat(j)
    enddo
    dlat(jm) = 2.0d0*(elat(jm+1) - elat(jm))

    do j = 1, jm
       gw(j)     = sine(j+1) - sine(j)
       cosp(j)   = gw(j) / dlat(j)
       dtdx5(j)  = 0.5d0 * dt / (dlon*ae*cosp(j))
       dtdy5(j)  = 0.5d0 * dt / (ae*dlat(j))
    enddo

    ! Open the forward tape for READING (records are traversed in reverse
    ! during the adjoint pass).  Called once, before the first
    ! Tpcore_FvDas_Adj.
    CALL Qadv_Tape_Open_Read( IM, JM, KM )

  END SUBROUTINE Init_Tpcore_Adj
!------------------------------------------------------------------------------
  SUBROUTINE Exit_Tpcore_Adj
    CALL Qadv_Tape_Close()
    IF ( ALLOCATED( cosp   ) ) DEALLOCATE( cosp   )
    IF ( ALLOCATED( cose   ) ) DEALLOCATE( cose   )
    IF ( ALLOCATED( gw     ) ) DEALLOCATE( gw     )
    IF ( ALLOCATED( dtdx5  ) ) DEALLOCATE( dtdx5  )
    IF ( ALLOCATED( dtdy5  ) ) DEALLOCATE( dtdy5  )
    IF ( ALLOCATED( DLAT   ) ) DEALLOCATE( DLAT   )
  END SUBROUTINE Exit_Tpcore_Adj

!------------------------------------------------------------------------------
!  Forward setup routines (FAITHFUL COPIES from Tpcore_FvDas_Mod).
!------------------------------------------------------------------------------

  SUBROUTINE Set_Lmts( ilmt, jlmt, klmt, I2_GL, J2_GL, iord, jord, kord )
    INTEGER, INTENT(IN)  :: I2_GL, J2_GL, iord, jord, kord
    INTEGER, INTENT(OUT) :: ilmt, jlmt, klmt
    INTEGER :: j2_glm1
    j2_glm1 = j2_gl - 1
    if (IORD <= 0) then
       if (i2_gl >= 144) then
          ilmt = 0
       else if (i2_gl >= 72) then
          ilmt = 1
       else
          ilmt = 2
       end if
    else
       ilmt = IORD - 3
    end if
    if (JORD <= 0) then
       if (j2_glm1 >= 90) then
          jlmt = 0
       else if (j2_glm1 >= 45) then
          jlmt = 1
       else
          jlmt = 2
       end if
    else
       jlmt = JORD - 3
    end if
    klmt = Max((KORD-3), 0)
  END SUBROUTINE Set_Lmts

!------------------------------------------------------------------------------
  SUBROUTINE Set_Press_Terms( dap, dbk, pres1, pres2, delp1, delpm, pu, &
                              JU1_GL, J2_GL, ILO, IHI, JULO, JHI, J1P, J2P, &
                              I1, I2, JU1, J2 )
    INTEGER, INTENT(IN) :: JU1_GL, J2_GL, ILO, IHI, JULO, JHI, J1P, J2P
    INTEGER, INTENT(IN) :: I1, I2, JU1, J2
    REAL*8,  INTENT(IN) :: dap, dbk
    REAL*8,  INTENT(IN) :: pres1(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN) :: pres2(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(OUT):: delp1(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(OUT):: delpm(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(OUT):: pu(ILO:IHI, JULO:JHI)
    INTEGER :: il, ij

    delp1(:,:) = dap + (dbk * pres1(:,:))
    delpm(:,:) = dap + (dbk * 0.5d0 * (pres1(:,:) + pres2(:,:)))

    do ij = j1p, j2p
       pu(1,ij) = 0.5d0 * (delpm(1,ij) + delpm(i2,ij))
       do il = i1+1, i2
          pu(il,ij) = 0.5d0 * (delpm(il,ij) + delpm(il-1,ij))
       end do
    end do
  END SUBROUTINE Set_Press_Terms

!------------------------------------------------------------------------------
  SUBROUTINE Calc_Courant( cose, delpm, pu, xmass, ymass, crx, cry, &
                           J1P, J2P, JU1_GL, J2_GL, ILO, IHI, JULO, JHI, &
                           I1, I2, JU1, J2 )
    INTEGER, INTENT(IN) :: J1P, J2P, JU1_GL, J2_GL, ILO, IHI, JULO, JHI
    INTEGER, INTENT(IN) :: I1, I2, JU1, J2
    REAL*8,  INTENT(IN) :: cose(JU1_GL:J2_GL)
    REAL*8,  INTENT(IN) :: delpm(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN) :: pu(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN) :: xmass(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN) :: ymass(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(OUT):: crx(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(OUT):: cry(ILO:IHI, JULO:JHI)
    INTEGER :: ij

    crx(:,:) = 0.0d0
    cry(:,:) = 0.0d0

    do ij = j1p, j2p
       crx(:,ij) = xmass(:,ij) / pu(:,ij)
       cry(:,ij) = ymass(:,ij) / &
                   ((0.5d0 * cose(ij)) * (delpm(:,ij) + delpm(:,ij-1)))
    end do
    cry(:,j2p+1) = ymass(:,j2p+1) / &
                   ((0.5d0 * cose(j2p+1)) * (delpm(:,j2p+1) + delpm(:,j2p)))
  END SUBROUTINE Calc_Courant

!------------------------------------------------------------------------------
  SUBROUTINE Do_Divergence_Pole_Sum( do_reduction, geofac_pc, dpi, ymass, &
                                     I1_GL, I2_GL, J1P, J2P, JU1_GL, J2_GL, &
                                     ILO, IHI, JULO, JHI, I1, I2, JU1, J2 )
    INTEGER, INTENT(IN) :: I1_GL, I2_GL, J1P, J2P, JU1_GL, J2_GL
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, I1, I2, JU1, J2
    LOGICAL, INTENT(IN) :: do_reduction
    REAL*8,  INTENT(IN) :: geofac_pc
    REAL*8,  INTENT(IN) :: ymass(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(OUT):: dpi(I1:I2, JU1:J2)
    INTEGER :: il
    REAL*8  :: ri2, mean_np, mean_sp, sumnp, sumsp

    ri2 = i2_gl

    if (ju1 == ju1_gl) then
       sumsp = 0.0d0
       do il = i1, i2
          sumsp = sumsp + ymass(il,j1p)
       end do
       mean_sp = -sumsp / ri2 * geofac_pc
       do il = i1, i2
          dpi(il,ju1) = mean_sp
       end do
    end if

    if (j2 == j2_gl) then
       sumnp = 0.0d0
       do il = i1, i2
          sumnp = sumnp + ymass(il,j2p+1)
       end do
       mean_np = sumnp / ri2 * geofac_pc
       do il = i1, i2
          dpi(il,j2) = mean_np
       end do
    end if
  END SUBROUTINE Do_Divergence_Pole_Sum

!------------------------------------------------------------------------------
  SUBROUTINE Calc_Divergence( do_reduction, geofac_pc, geofac, dpi, &
                              xmass, ymass, J1P, J2P, I1_GL, I2_GL, &
                              JU1_GL, J2_GL, ILO, IHI, JULO, JHI, &
                              I1, I2, JU1, J2 )
    INTEGER, INTENT(IN) :: J1P, J2P, I1_GL, I2_GL, JU1_GL, J2_GL
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, I1, I2, JU1, J2
    LOGICAL, INTENT(IN) :: do_reduction
    REAL*8,  INTENT(IN) :: geofac_pc
    REAL*8,  INTENT(IN) :: geofac(JU1_GL:J2_GL)
    REAL*8,  INTENT(IN) :: xmass(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN) :: ymass(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(OUT):: dpi(I1:I2, JU1:J2)
    INTEGER :: il, ij

    do ij = j1p, j2p
       dpi(:,ij) = (ymass(:,ij) - ymass(:,ij+1)) * geofac(ij)
       do il = i1, i2-1
          dpi(il,ij) = dpi(il,ij) + xmass(il,ij) - xmass(il+1,ij)
       end do
       dpi(i2,ij) = dpi(i2,ij) + xmass(i2,ij) - xmass(1,ij)
    end do

    call Do_Divergence_Pole_Sum( do_reduction, geofac_pc, dpi, ymass, &
         i1_gl, i2_gl, j1p, j2p, ju1_gl, j2_gl, ilo, ihi, julo, jhi, &
         i1, i2, ju1, j2 )

    if (j1p /= ju1_gl+1) then
       dpi(:,ju1+1) = dpi(:,ju1)
       dpi(:,j2-1)  = dpi(:,j2)
    end if
  END SUBROUTINE Calc_Divergence

!------------------------------------------------------------------------------
  SUBROUTINE Do_Cross_Terms_Pole_I2d2( cry, va, I1_GL, I2_GL, JU1_GL, &
                                       J2_GL, J1P, ILO, IHI, JULO, JHI, &
                                       I1, I2, JU1, J2 )
    INTEGER, INTENT(IN) :: I1_GL, I2_GL, JU1_GL, J2_GL, J1P
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, I1, I2, JU1, J2
    REAL*8,  INTENT(IN) :: cry(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(OUT):: va(ILO:IHI, JULO:JHI)
    INTEGER :: i2d2, il

    i2d2 = i2_gl / 2

    if (j1p == ju1_gl+1) then
       if (ju1 == ju1_gl) then
          do il = i1, i2d2
             va(il,ju1) = 0.5d0 * (cry(il,ju1+1) - cry(il+i2d2,ju1+1))
             va(il+i2d2,ju1) = -va(il,ju1)
          end do
       end if
       if (j2 == j2_gl) then
          do il = i1, i2d2
             va(il,j2) = 0.5d0 * (cry(il,j2) - cry(il+i2d2,j2-1))
             va(il+i2d2,j2) = -va(il,j2)
          end do
       end if
    end if
  END SUBROUTINE Do_Cross_Terms_Pole_I2d2

!------------------------------------------------------------------------------
  SUBROUTINE Set_Cross_Terms( crx, cry, ua, va, J1P, J2P, I1_GL, I2_GL, &
                              JU1_GL, J2_GL, ILO, IHI, JULO, JHI, I1, I2, &
                              JU1, J2, CROSS )
    INTEGER, INTENT(IN) :: J1P, J2P, I1_GL, I2_GL, JU1_GL, J2_GL
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, I1, I2, JU1, J2
    REAL*8,  INTENT(IN) :: crx(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN) :: cry(ILO:IHI, JULO:JHI)
    LOGICAL, INTENT(IN) :: CROSS
    REAL*8,  INTENT(OUT):: ua(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(OUT):: va(ILO:IHI, JULO:JHI)
    INTEGER :: il, ij

    if (.not. CROSS) then
       ua(:,:) = 0.0d0
       va(:,:) = 0.0d0
    else
       do ij = j1p, j2p
          do il = i1, i2-1
             ua(il,ij) = 0.5d0 * (crx(il,ij) + crx(il+1,ij))
          end do
          ua(i2,ij) = 0.5d0 * (crx(i2,ij) + crx(1,ij))
       end do
       do ij = ju1+1, j2-1
          do il = i1, i2
             va(il,ij) = 0.5d0 * (cry(il,ij) + cry(il,ij+1))
          end do
       end do
       call Do_Cross_Terms_Pole_I2d2( cry, va, i1_gl, i2_gl, ju1_gl, j2_gl, &
            j1p, ilo, ihi, julo, jhi, i1, i2, ju1, j2 )
    end if
  END SUBROUTINE Set_Cross_Terms

!------------------------------------------------------------------------------
  SUBROUTINE Calc_Vert_Mass_Flux( dbk, dps_ctm, dpi, wz, I1, I2, JU1, J2, &
                                  K1, K2 )
    INTEGER, INTENT(IN) :: I1, I2, JU1, J2, K1, K2
    REAL*8,  INTENT(IN) :: dbk(K1:K2)
    REAL*8,  INTENT(IN) :: dps_ctm(I1:I2, JU1:J2)
    REAL*8,  INTENT(IN) :: dpi(I1:I2, JU1:J2, K1:K2)
    REAL*8,  INTENT(OUT):: wz(I1:I2, JU1:J2, K1:K2)
    INTEGER :: ik, ij, il

    do ij = ju1, j2
       do il = i1, i2
          wz(il,ij,k1) = dpi(il,ij,k1) - (dbk(k1) * dps_ctm(il,ij))
          wz(il,ij,k2) = 0.0d0
       end do
    end do
    do ik = k1+1, k2-1
       do ij = ju1, j2
          do il = i1, i2
             wz(il,ij,ik) = wz(il,ij,ik-1) + dpi(il,ij,ik) - &
                            (dbk(ik) * dps_ctm(il,ij))
          end do
       end do
    end do
  END SUBROUTINE Calc_Vert_Mass_Flux

!------------------------------------------------------------------------------
  SUBROUTINE Set_Jn_Js( jn, js, crx, ILO, IHI, JULO, JHI, JU1_GL, J2_GL, &
                        J1P, J2P, I1, I2, JU1, J2, K1, K2 )
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, JU1_GL, J2_GL, J1P, J2P
    INTEGER, INTENT(IN) :: I1, I2, JU1, J2, K1, K2
    REAL*8,  INTENT(IN) :: crx(ILO:IHI, JULO:JHI, K1:K2)
    INTEGER, INTENT(OUT):: jn(K1:K2), js(K1:K2)
    INTEGER :: il, ij, ik, jn0, js0, jst, jend

    js0  = (j2_gl + 1) / 2
    jn0  = j2_gl - js0 + 1
    jst  = Max(ju1, j1p)
    jend = Min(j2, js0)

    ikloop1: do ik = k1, k2
       js(ik) = j1p
       do ij = jend, jst, -1
          do il = i1, i2
             if (Abs(crx(il,ij,ik)) > 1.0d0) then
                js(ik) = ij
                cycle ikloop1
             end if
          end do
       end do
    end do ikloop1

    jst  = Max(ju1, jn0)
    jend = Min(j2, j2p)

    ikloop2: do ik = k1, k2
       jn(ik) = j2p
       do ij = jst, jend
          do il = i1, i2
             if (Abs(crx(il,ij,ik)) > 1.0d0) then
                jn(ik) = ij
                cycle ikloop2
             end if
          end do
       end do
    end do ikloop2
  END SUBROUTINE Set_Jn_Js

!------------------------------------------------------------------------------
  SUBROUTINE Average_Press_Poles( area_1D, press, I1, I2, JU1, J2, &
                                  ILO, IHI, JULO, JHI )
    INTEGER, INTENT(IN) :: I1, I2, JU1, J2, ILO, IHI, JULO, JHI
    REAL*8,  INTENT(IN) :: area_1D(JU1:J2)
    REAL*8,  INTENT(INOUT) :: press(ILO:IHI, JULO:JHI)
    INTEGER :: i, j
    REAL*8  :: meanp, rel_area(JU1:J2), sum_area

    sum_area = SUM( area_1D ) * DBLE( I2 )
    do j = JU1, J2
       rel_area(j) = area_1D(j) / sum_area
    enddo

    sum_area = SUM( rel_area( JU1:JU1+1 ) ) * DBLE( I2 )
    meanp = 0.d0
    do j = JU1, JU1+1
       do i = I1, I2
          meanp = meanp + ( rel_area(j) * press(i,j) )
       enddo
    enddo
    press( :, JU1:JU1+1 ) = meanp / sum_area

    sum_area = SUM( rel_area( J2-1:J2 ) ) * DBLE( I2 )
    meanp = 0.d0
    do j = J2-1, J2
       do i = I1, I2
          meanp = meanp + ( rel_area(j) * press(i,j) )
       enddo
    enddo
    press( :, J2-1:J2 ) = meanp / sum_area
  END SUBROUTINE Average_Press_Poles

!------------------------------------------------------------------------------
!  Forward cross-term routines (faithful copies, needed to recompute q_adv
!  = q + ady + adx from the tape-read forward tracer inside the adjoint driver).
!------------------------------------------------------------------------------

  SUBROUTINE Calc_Advec_Cross_Terms( jn, js, qq1, qqu, qqv, ua, va, J1P, J2P, &
                                     I2_GL, JU1_GL, J2_GL, ILO, IHI, JULO, &
                                     JHI, I1, I2, JU1, J2, CROSS )
    INTEGER, INTENT(IN)  :: J1P, J2P, I2_GL, JU1_GL, J2_GL
    INTEGER, INTENT(IN)  :: I1, I2, JU1, J2, ILO, IHI, JULO, JHI
    INTEGER, INTENT(IN)  :: Jn, Js
    REAL*8,  INTENT(IN)  :: qq1(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)  :: ua (ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)  :: va (ILO:IHI, JULO:JHI)
    LOGICAL, INTENT(IN)  :: CROSS
    REAL*8,  INTENT(OUT) :: qqu(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(OUT) :: qqv(ILO:IHI, JULO:JHI)
    INTEGER :: i, il, ij, iu, jv
    REAL*8  :: ril, rij, riu, ru
    REAL*8  :: qtmp(-i2/3:i2+i2/3, julo:jhi)

    do ij = julo, jhi
       do i = 1, i2
          qtmp(i,ij) = qq1(i,ij)
       enddo
       do il = -i2/3, 0
          qtmp(il,ij) = qq1(i2+il,ij)
       enddo
       do il = i2+1, i2+i2/3
          qtmp(il,ij) = qq1(il-i2,ij)
       enddo
    enddo

    if (.not. CROSS) then
       qqu(:,:) = qq1(:,:)
       qqv(:,:) = qq1(:,:)
    else
       qqu(:,:) = 0.0d0
       qqv(:,:) = 0.0d0
       do ij = j1p, j2p
          if ((ij <= js) .or. (ij >= jn)) then
             do il = i1, i2
                iu  = ua(il,ij)
                riu = iu
                ru  = ua(il,ij) - riu
                iu  = il - iu
                if (ua(il,ij) >= 0.0d0) then
                   qqu(il,ij) = qtmp(iu,ij) + &
                                ru * (qtmp(iu-1,ij) - qtmp(iu,ij))
                else
                   qqu(il,ij) = qtmp(iu,ij) + &
                                ru * (qtmp(iu,ij) - qtmp(iu+1,ij))
                end if
                qqu(il,ij) = qqu(il,ij) - qtmp(il,ij)
             end do
          else
             do il = i1, i2
                ril = il
                iu  = ril - ua(il,ij)
                qqu(il,ij) = ua(il,ij) * (qtmp(iu,ij) - qtmp(iu+1,ij))
             end do
          end if
          do il = i1, i2
             rij = ij
             jv  = rij - va(il,ij)
             qqv(il,ij) = va(il,ij) * (qtmp(il,jv) - qtmp(il,jv+1))
          end do
       end do
       do ij = ju1, j2
          do il = i1, i2
             qqu(il,ij) = qtmp(il,ij) + (0.5d0 * qqu(il,ij))
             qqv(il,ij) = qtmp(il,ij) + (0.5d0 * qqv(il,ij))
          enddo
       enddo
    end if
  END SUBROUTINE Calc_Advec_Cross_Terms

!------------------------------------------------------------------------------
  SUBROUTINE Xadv_Dao2( iad, jn, js, adx, qqv, ua, ILO, IHI, JULO, JHI, &
                        JU1_GL, J2_GL, J1P, J2P, I1, I2, JU1, J2 )
    INTEGER, INTENT(IN)  :: J1P, J2P, JU1_GL, J2_GL
    INTEGER, INTENT(IN)  :: I1, I2, JU1, J2, ILO, IHI, JULO, JHI
    INTEGER, INTENT(IN)  :: iad, jn, js
    REAL*8,  INTENT(IN)  :: qqv(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)  :: ua(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(OUT) :: adx(ILO:IHI, JULO:JHI)
    INTEGER :: il, ij, iu
    REAL*8  :: a1, b1, c1, rdiff, ril, riu, ru
    REAL*8  :: qtmp(-i2/3:i2+i2/3, julo:jhi)

    adx = 0.0d0
    do ij = julo, jhi
       do il = 1, i2
          qtmp(il,ij) = qqv(il,ij)
       enddo
       do il = -i2/3, 0
          qtmp(il,ij) = qqv(i2+il,ij)
       enddo
       do il = i2+1, i2+i2/3
          qtmp(il,ij) = qqv(il-i2,ij)
       enddo
    enddo

    if (iad == 1) then
       do ij = j1p, j2p
          if ((ij <= js) .or. (ij >= jn)) then
             do il = i1, i2
                iu  = ua(il,ij)
                riu = iu
                ru  = ua(il,ij) - riu
                iu  = il - iu
                if (ua(il,ij) >= 0.0d0) then
                   rdiff = qtmp(iu-1,ij) - qtmp(iu,ij)
                else
                   rdiff = qtmp(iu,ij)   - qtmp(iu+1,ij)
                end if
                adx(il,ij) = (qtmp(iu,ij) - qtmp(il,ij)) + (ru * rdiff)
             end do
          else
             do il = i1, i2
                ril = il
                iu  = ril - ua(il,ij)
                adx(il,ij) = ua(il,ij) * (qtmp(iu,ij) - qtmp(iu+1,ij))
             end do
          end if
       end do
    else if (iad == 2) then
       do ij = j1p, j2p
          if ((ij <= js) .or. (ij >= jn)) then
             do il = i1, i2
                iu  = Nint(ua(il,ij))
                riu = iu
                ru  = riu - ua(il,ij)
                iu  = il - iu
                a1 = 0.5d0 * (qtmp(iu+1,ij) + qtmp(iu-1,ij)) - qtmp(iu,ij)
                b1 = 0.5d0 * (qtmp(iu+1,ij) - qtmp(iu-1,ij))
                c1 = qtmp(iu,ij) - qtmp(il,ij)
                adx(il,ij) = (ru * ((a1 * ru) + b1)) + c1
             end do
          else
             do il = i1, i2
                iu  = Nint(ua(il,ij))
                riu = iu
                ru  = riu - ua(il,ij)
                iu  = il - iu
                a1 = 0.5d0 * (qtmp(iu+1,ij) + qtmp(iu-1,ij)) - qtmp(iu,ij)
                b1 = 0.5d0 * (qtmp(iu+1,ij) - qtmp(iu-1,ij))
                c1 = qtmp(iu,ij) - qtmp(il,ij)
                adx(il,ij) = (ru * ((a1 * ru) + b1)) + c1
             end do
          end if
       end do
    end if

    if (ju1 == ju1_gl) then
       adx(i1:i2,ju1) = 0.0d0
       if (j1p /= ju1_gl+1) then
          adx(i1:i2,ju1+1) = 0.0d0
       end if
    end if
    if (j2 == j2_gl) then
       adx(i1:i2,j2) = 0.0d0
       if (j1p /= ju1_gl+1) then
          adx(i1:i2,j2-1) = 0.0d0
       end if
    end if
  END SUBROUTINE Xadv_Dao2

!------------------------------------------------------------------------------
  SUBROUTINE Do_Yadv_Pole_I2d2( qqu, qquwk, I1_GL, I2_GL, JU1_GL, J2_GL, J1P, &
                                ILO, IHI, JULO, JHI, I1, I2, JU1, J2 )
    INTEGER, INTENT(IN)  :: J1P, I1_GL, I2_GL, JU1_GL, J2_GL
    INTEGER, INTENT(IN)  :: I1, I2, JU1, J2, ILO, IHI, JULO, JHI
    REAL*8,  INTENT(IN)  :: qqu(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(OUT) :: qquwk(ILO:IHI, JULO-2:JHI+2)
    INTEGER :: i2d2, il, inb

    i2d2 = i2_gl / 2
    if (j1p == ju1_gl+1) then
       if (ju1 == ju1_gl) then
          do il = i1, i2d2
             do inb = 1, 2
                qquwk(il,     ju1-inb) = qqu(il+i2d2,ju1+inb)
                qquwk(il+i2d2,ju1-inb) = qqu(il,     ju1+inb)
             end do
          end do
       end if
       if (j2 == j2_gl) then
          do il = i1, i2d2
             do inb = 1, 2
                qquwk(il,     j2+inb) = qqu(il+i2d2,j2-inb)
                qquwk(il+i2d2,j2+inb) = qqu(il,     j2-inb)
             end do
          end do
       end if
    end if
  END SUBROUTINE Do_Yadv_Pole_I2d2

!------------------------------------------------------------------------------
  SUBROUTINE Do_Yadv_Pole_Sum( ady, I1_GL, I2_GL, JU1_GL, J2_GL, J1P, &
                               ILO, IHI, JULO, JHI, I1, I2, JU1, J2 )
    INTEGER, INTENT(IN)    :: J1P, I1_GL, I2_GL, JU1_GL, J2_GL
    INTEGER, INTENT(IN)    :: I1, I2, JU1, J2, ILO, IHI, JULO, JHI
    REAL*8,  INTENT(INOUT) :: ady(ILO:IHI, JULO:JHI)
    INTEGER :: il
    REAL*8  :: sumnp, sumsp
    LOGICAL :: IS_EXT_POLAR_CAP

    IS_EXT_POLAR_CAP = ( J1P == JU1_GL + 2 )
    sumsp = 0.0d0
    sumnp = 0.0d0
    if ( IS_EXT_POLAR_CAP ) then
       do il = i1, i2
          sumsp = sumsp + ady(il,ju1+1)
          sumnp = sumnp + ady(il,j2-1)
       end do
    else
       do il = i1, i2
          sumsp = sumsp + ady(il,ju1)
          sumnp = sumnp + ady(il,j2)
       end do
    end if
    sumsp = sumsp / i2_gl
    sumnp = sumnp / i2_gl
    if ( IS_EXT_POLAR_CAP ) then
       do il = i1, i2
          ady(il,ju1+1) = sumsp
          ady(il,ju1)   = sumsp
          ady(il,j2-1) = sumnp
          ady(il,j2)   = sumnp
       end do
    else
       do il = i1, i2
          ady(il,ju1) = sumsp
          ady(il,j2) = sumnp
       end do
    end if
  END SUBROUTINE Do_Yadv_Pole_Sum

!------------------------------------------------------------------------------
  SUBROUTINE Yadv_Dao2( iad, ady, qqu, va, I1_GL, I2_GL, JU1_GL, J2_GL, J1P, &
                        J2P, ILO, IHI, JULO, JHI, I1, I2, JU1, J2 )
    INTEGER, INTENT(IN)  :: J1P, J2P, I1_GL, I2_GL, JU1_GL, J2_GL
    INTEGER, INTENT(IN)  :: I1, I2, JU1, J2, ILO, IHI, JULO, JHI
    INTEGER, INTENT(IN)  :: iad
    REAL*8,  INTENT(IN)  :: qqu(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)  :: va(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(OUT) :: ady(ILO:IHI, JULO:JHI)
    INTEGER :: il, ij, jv
    REAL*8  :: a1, b1, c1, rij, rjv, rv
    REAL*8  :: qquwk(ilo:ihi, julo-2:jhi+2)

    ady = 0.0d0
    do ij = julo, jhi
       qquwk(:,ij) = qqu(:,ij)
    end do
    call Do_Yadv_Pole_I2d2( qqu, qquwk, i1_gl, i2_gl, ju1_gl, j2_gl, j1p, &
                            ilo, ihi, julo, jhi, i1, i2, ju1, j2 )
    if (iad == 1) then
       do ij = j1p-1, j2p+1
          do il = i1, i2
             rij = ij
             jv  = rij - va(il,ij)
             ady(il,ij) = va(il,ij) * (qquwk(il,jv) - qquwk(il,jv+1))
          end do
       end do
    else if (iad == 2) then
       do ij = j1p-1, j2p+1
          do il = i1, i2
             jv  = Nint(va(il,ij))
             rjv = jv
             rv  = rjv - va(il,ij)
             jv  = ij - jv
             a1 = 0.5d0 * (qquwk(il,jv+1) + qquwk(il,jv-1)) - qquwk(il,jv)
             b1 = 0.5d0 * (qquwk(il,jv+1) - qquwk(il,jv-1))
             c1 = qquwk(il,jv) - qquwk(il,ij)
             ady(il,ij) = (rv * ((a1 * rv) + b1)) + c1
          end do
       end do
    end if
    call Do_Yadv_Pole_Sum( ady, i1_gl, i2_gl, ju1_gl, j2_gl, j1p, &
                           ilo, ihi, julo, jhi, i1, i2, ju1, j2 )
  END SUBROUTINE Yadv_Dao2

!------------------------------------------------------------------------------
!  Adjoint (transpose) stage routines.
!------------------------------------------------------------------------------

  SUBROUTINE Calc_Advec_Cross_Terms_Adj( jn, js, qq1_bar, qqu_bar, qqv_bar, &
                                         ua, va, J1P, J2P, I2_GL, JU1_GL, &
                                         J2_GL, ILO, IHI, JULO, JHI, I1, I2, &
                                         JU1, J2 )
!
! Transpose of Calc_Advec_Cross_Terms (CROSS=.true.).  Linear in qq1;
! coefficients frozen from ua/va.
!
    INTEGER, INTENT(IN) :: jn, js
    INTEGER, INTENT(IN) :: J1P, J2P, I2_GL, JU1_GL, J2_GL
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, I1, I2, JU1, J2
    REAL*8,  INTENT(INOUT) :: qq1_bar(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)    :: qqu_bar(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)    :: qqv_bar(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)    :: ua(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)    :: va(ILO:IHI, JULO:JHI)
    INTEGER :: il, ij, iu, jv
    REAL*8  :: ril, rij, riu, ru, w
    REAL*8  :: qtmp_bar(-i2/3:i2+i2/3, julo:jhi)
    REAL*8  :: qqu_old_bar(ilo:ihi, julo:jhi)
    REAL*8  :: qqv_old_bar(ilo:ihi, julo:jhi)

    qtmp_bar(:,:)   = 0.0d0
    qqu_old_bar(:,:)= 0.0d0
    qqv_old_bar(:,:)= 0.0d0

    ! reverse final step: qqu = qtmp + 0.5*qqu_old ; qqv = qtmp + 0.5*qqv_old
    do ij = ju1, j2
       do il = i1, i2
          qtmp_bar(il,ij) = qtmp_bar(il,ij) + qqu_bar(il,ij) + qqv_bar(il,ij)
          qqu_old_bar(il,ij) = 0.5d0 * qqu_bar(il,ij)
          qqv_old_bar(il,ij) = 0.5d0 * qqv_bar(il,ij)
       end do
    end do

    ! reverse the ij loop
    do ij = j1p, j2p
       ! N-S part
       do il = i1, i2
          rij = ij
          jv  = rij - va(il,ij)
          w   = qqv_old_bar(il,ij)
          qtmp_bar(il,jv)   = qtmp_bar(il,jv)   + va(il,ij)*w
          qtmp_bar(il,jv+1) = qtmp_bar(il,jv+1) - va(il,ij)*w
       end do
       ! E-W part
       if ((ij <= js) .or. (ij >= jn)) then
          ! polar
          do il = i1, i2
             iu  = ua(il,ij)
             riu = iu
             ru  = ua(il,ij) - riu
             iu  = il - iu
             w   = qqu_old_bar(il,ij)
             if (ua(il,ij) >= 0.0d0) then
                qtmp_bar(iu,ij)   = qtmp_bar(iu,ij)   + (1.0d0 - ru)*w
                qtmp_bar(iu-1,ij) = qtmp_bar(iu-1,ij) + ru*w
             else
                qtmp_bar(iu,ij)   = qtmp_bar(iu,ij)   + (1.0d0 + ru)*w
                qtmp_bar(iu+1,ij) = qtmp_bar(iu+1,ij) - ru*w
             end if
             qtmp_bar(il,ij) = qtmp_bar(il,ij) - w
          end do
       else
          ! interior
          do il = i1, i2
             ril = il
             iu  = ril - ua(il,ij)
             w   = qqu_old_bar(il,ij)
             qtmp_bar(iu,ij)   = qtmp_bar(iu,ij)   + ua(il,ij)*w
             qtmp_bar(iu+1,ij) = qtmp_bar(iu+1,ij) - ua(il,ij)*w
          end do
       end if
    end do

    ! reverse qtmp circular fill -> qq1_bar
    do ij = julo, jhi
       do il = 1, i2
          qq1_bar(il,ij) = qq1_bar(il,ij) + qtmp_bar(il,ij)
       end do
       do il = -i2/3, 0
          qq1_bar(i2+il,ij) = qq1_bar(i2+il,ij) + qtmp_bar(il,ij)
       end do
       do il = i2+1, i2+i2/3
          qq1_bar(il-i2,ij) = qq1_bar(il-i2,ij) + qtmp_bar(il,ij)
       end do
    end do
  END SUBROUTINE Calc_Advec_Cross_Terms_Adj

!------------------------------------------------------------------------------
  SUBROUTINE Xadv_Dao2_Adj( iad, jn, js, adx_bar, qqv_bar, ua, ILO, IHI, &
                            JULO, JHI, JU1_GL, J2_GL, J1P, J2P, I1, I2, &
                            JU1, J2 )
!
! Transpose of Xadv_Dao2 (iad=2 branch; linear).  adx = ru^2*a1 + ru*b1 + c1.
!
    INTEGER, INTENT(IN) :: iad, jn, js
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, JU1_GL, J2_GL, J1P, J2P
    INTEGER, INTENT(IN) :: I1, I2, JU1, J2
    REAL*8,  INTENT(IN)    :: adx_bar(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(INOUT) :: qqv_bar(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)    :: ua(ILO:IHI, JULO:JHI)
    INTEGER :: il, ij, iu
    REAL*8  :: riu, ru, w
    REAL*8  :: qtmp_bar(-i2/3:i2+i2/3, julo:jhi)
    REAL*8  :: adx_bar_work(ilo:ihi, julo:jhi)

    adx_bar_work(:,:) = adx_bar(:,:)

    ! reverse pole zeroing (forward set adx=0 at these cells)
    if (ju1 == ju1_gl) then
       adx_bar_work(i1:i2, ju1) = 0.0d0
       if (j1p /= ju1_gl+1) then
          adx_bar_work(i1:i2, ju1+1) = 0.0d0
       end if
    end if
    if (j2 == j2_gl) then
       adx_bar_work(i1:i2, j2) = 0.0d0
       if (j1p /= ju1_gl+1) then
          adx_bar_work(i1:i2, j2-1) = 0.0d0
       end if
    end if

    qtmp_bar(:,:) = 0.0d0

    ! reverse ij loop (iad==2; polar and interior are identical)
    do ij = j1p, j2p
       do il = i1, i2
          iu  = Nint(ua(il,ij))
          riu = iu
          ru  = riu - ua(il,ij)
          iu  = il - iu
          w   = adx_bar_work(il,ij)
          qtmp_bar(iu+1,ij) = qtmp_bar(iu+1,ij) + (0.5d0*ru*ru + 0.5d0*ru)*w
          qtmp_bar(iu-1,ij) = qtmp_bar(iu-1,ij) + (0.5d0*ru*ru - 0.5d0*ru)*w
          qtmp_bar(iu,ij)   = qtmp_bar(iu,ij)   + (1.0d0 - ru*ru)*w
          qtmp_bar(il,ij)   = qtmp_bar(il,ij)   - w
       end do
    end do

    ! reverse qtmp fill -> qqv_bar
    do ij = julo, jhi
       do il = 1, i2
          qqv_bar(il,ij) = qqv_bar(il,ij) + qtmp_bar(il,ij)
       end do
       do il = -i2/3, 0
          qqv_bar(i2+il,ij) = qqv_bar(i2+il,ij) + qtmp_bar(il,ij)
       end do
       do il = i2+1, i2+i2/3
          qqv_bar(il-i2,ij) = qqv_bar(il-i2,ij) + qtmp_bar(il,ij)
       end do
    end do
  END SUBROUTINE Xadv_Dao2_Adj

!------------------------------------------------------------------------------
  SUBROUTINE Do_Yadv_Pole_I2d2_Adj( qqu_bar, qquwk_bar, I1_GL, I2_GL, &
                                    JU1_GL, J2_GL, J1P, ILO, IHI, JULO, JHI, &
                                    I1, I2, JU1, J2 )
!
! Transpose of Do_Yadv_Pole_I2d2 (ghost fill at poles).  No-op when
! j1p == ju1_gl+1 (enlarged polar cap).
!
    INTEGER, INTENT(IN) :: I1_GL, I2_GL, JU1_GL, J2_GL, J1P
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, I1, I2, JU1, J2
    REAL*8,  INTENT(INOUT) :: qqu_bar(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)    :: qquwk_bar(ILO:IHI, JULO-2:JHI+2)
    INTEGER :: il, inb, i2d2

    i2d2 = i2_gl / 2

    if (j1p == ju1_gl+1) then
       if (ju1 == ju1_gl) then
          do il = i1, i2d2
             do inb = 1, 2
                qqu_bar(il+i2d2, ju1+inb) = qqu_bar(il+i2d2, ju1+inb) + &
                                            qquwk_bar(il, ju1-inb)
                qqu_bar(il, ju1+inb) = qqu_bar(il, ju1+inb) + &
                                       qquwk_bar(il+i2d2, ju1-inb)
             end do
          end do
       end if
       if (j2 == j2_gl) then
          do il = i1, i2d2
             do inb = 1, 2
                qqu_bar(il+i2d2, j2-inb) = qqu_bar(il+i2d2, j2-inb) + &
                                           qquwk_bar(il, j2+inb)
                qqu_bar(il, j2-inb) = qqu_bar(il, j2-inb) + &
                                      qquwk_bar(il+i2d2, j2+inb)
             end do
          end do
       end if
    end if
  END SUBROUTINE Do_Yadv_Pole_I2d2_Adj

!------------------------------------------------------------------------------
  SUBROUTINE Do_Yadv_Pole_Sum_Adj( ady_bar, I1_GL, I2_GL, JU1_GL, J2_GL, &
                                   J1P, ILO, IHI, JULO, JHI, I1, I2, JU1, J2 )
!
! Transpose of Do_Yadv_Pole_Sum (in-place).  Reconstructs the pre-sum ady
! adjoint at the pole rows.
!
    INTEGER, INTENT(IN) :: I1_GL, I2_GL, JU1_GL, J2_GL, J1P
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, I1, I2, JU1, J2
    REAL*8,  INTENT(INOUT) :: ady_bar(ILO:IHI, JULO:JHI)
    LOGICAL :: is_ext
    REAL*8  :: ssp, snp
    INTEGER :: il

    is_ext = (J1P == JU1_GL + 2)

    if (is_ext) then
       ssp = 0.0d0
       snp = 0.0d0
       do il = i1, i2
          ssp = ssp + ady_bar(il,ju1+1) + ady_bar(il,ju1)
          snp = snp + ady_bar(il,j2-1)  + ady_bar(il,j2)
       end do
       ssp = ssp / i2_gl
       snp = snp / i2_gl
       do il = i1, i2
          ady_bar(il,ju1+1) = ssp
          ady_bar(il,ju1)   = 0.0d0
          ady_bar(il,j2-1)  = snp
          ady_bar(il,j2)    = 0.0d0
       end do
    else
       ssp = 0.0d0
       snp = 0.0d0
       do il = i1, i2
          ssp = ssp + ady_bar(il,ju1)
          snp = snp + ady_bar(il,j2)
       end do
       ssp = ssp / i2_gl
       snp = snp / i2_gl
       do il = i1, i2
          ady_bar(il,ju1) = ssp
          ady_bar(il,j2)  = snp
       end do
    end if
  END SUBROUTINE Do_Yadv_Pole_Sum_Adj

!------------------------------------------------------------------------------
  SUBROUTINE Yadv_Dao2_Adj( iad, ady_bar, qqu_bar, va, I1_GL, I2_GL, JU1_GL, &
                            J2_GL, J1P, J2P, ILO, IHI, JULO, JHI, I1, I2, &
                            JU1, J2 )
!
! Transpose of Yadv_Dao2 (iad=2 branch; linear).
!
    INTEGER, INTENT(IN) :: iad
    INTEGER, INTENT(IN) :: I1_GL, I2_GL, JU1_GL, J2_GL, J1P, J2P
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, I1, I2, JU1, J2
    REAL*8,  INTENT(IN)    :: ady_bar(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(INOUT) :: qqu_bar(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)    :: va(ILO:IHI, JULO:JHI)
    INTEGER :: il, ij, jv
    REAL*8  :: rij, rjv, rv, w
    REAL*8  :: ady_bar_work(ilo:ihi, julo:jhi)
    REAL*8  :: qquwk_bar(ilo:ihi, julo-2:jhi+2)

    ady_bar_work(:,:) = ady_bar(:,:)

    ! reverse Do_Yadv_Pole_Sum (in place)
    call Do_Yadv_Pole_Sum_Adj( ady_bar_work, i1_gl, i2_gl, ju1_gl, j2_gl, &
         j1p, ilo, ihi, julo, jhi, i1, i2, ju1, j2 )

    qquwk_bar(:,:) = 0.0d0

    ! reverse main loop (iad==2)
    do ij = j1p-1, j2p+1
       do il = i1, i2
          jv  = Nint(va(il,ij))
          rjv = jv
          rv  = rjv - va(il,ij)
          jv  = ij - jv
          w   = ady_bar_work(il,ij)
          qquwk_bar(il,jv+1) = qquwk_bar(il,jv+1) + (0.5d0*rv*rv + 0.5d0*rv)*w
          qquwk_bar(il,jv-1) = qquwk_bar(il,jv-1) + (0.5d0*rv*rv - 0.5d0*rv)*w
          qquwk_bar(il,jv)   = qquwk_bar(il,jv)   + (1.0d0 - rv*rv)*w
          qquwk_bar(il,ij)   = qquwk_bar(il,ij)   - w
       end do
    end do

    ! reverse ghost fill -> qqu_bar
    call Do_Yadv_Pole_I2d2_Adj( qqu_bar, qquwk_bar, i1_gl, i2_gl, ju1_gl, &
         j2_gl, j1p, ilo, ihi, julo, jhi, i1, i2, ju1, j2 )

    ! reverse copy qquwk(:,ij) = qqu(:,ij)
    do ij = julo, jhi
       do il = ilo, ihi
          qqu_bar(il,ij) = qqu_bar(il,ij) + qquwk_bar(il,ij)
       end do
    end do
  END SUBROUTINE Yadv_Dao2_Adj

!------------------------------------------------------------------------------
  SUBROUTINE Xtp_Adj( ilmt, jn, js, pu, crx, dq1_bar, qqv_bar, xmass, J1P, &
                      J2P, I2_GL, JU1_GL, J2_GL, ILO, IHI, JULO, JHI, I1, I2, &
                      JU1, J2, iord )
!
! Transpose of Xtp for IORD==1 (1st-order upwind).  Linear; coefficients
! frozen from crx/xmass/pu.  dq1_bar is INPUT (read-only); qqv_bar accumulates.
! TODO: IORD>1 (PPM / Fxppm / Xmist).
!
    INTEGER, INTENT(IN) :: ilmt, jn, js, iord
    INTEGER, INTENT(IN) :: J1P, J2P, I2_GL, JU1_GL, J2_GL
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, I1, I2, JU1, J2
    REAL*8,  INTENT(IN)    :: pu(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)    :: crx(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)    :: xmass(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)    :: dq1_bar(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(INOUT) :: qqv_bar(ILO:IHI, JULO:JHI)
    INTEGER :: il, ij, iu, ix, ic, isav
    REAL*8  :: ril, ric, rc, w
    REAL*8  :: qtmp_bar(-i2/3:i2+i2/3, julo:jhi)
    REAL*8  :: fx_bar(ilo:ihi, julo:jhi)

    fx_bar(:,:)   = 0.0d0
    qtmp_bar(:,:) = 0.0d0

    ! (0) reverse divergence: dq1(il) += fx(il)-fx(il+1); dq1(i2) += fx(i2)-fx(i1)
    do ij = j1p, j2p
       do il = i1, i2-1
          fx_bar(il,ij)   = fx_bar(il,ij)   + dq1_bar(il,ij)
          fx_bar(il+1,ij) = fx_bar(il+1,ij) - dq1_bar(il,ij)
       end do
       fx_bar(i2,ij) = fx_bar(i2,ij) + dq1_bar(i2,ij)
       fx_bar(i1,ij) = fx_bar(i1,ij) - dq1_bar(i2,ij)
    end do

    if (iord == 1) then
       ! reverse ij loop
       do ij = j1p, j2p
          if ((ij > js) .and. (ij < jn)) then
             ! interior: fx = qtmp(int(il-crx)) * xmass
             do il = i1, i2
                ril = il
                iu  = ril - crx(il,ij)
                w   = fx_bar(il,ij) * xmass(il,ij)
                qtmp_bar(iu,ij) = qtmp_bar(iu,ij) + w
             end do
          else
             ! polar: fx = [rc*qtmp(iu) + sum] * pu
             do il = i1, i2
                ic   = crx(il,ij)
                isav = il - ic
                ril  = il
                iu   = ril - crx(il,ij)
                ric  = ic
                rc   = crx(il,ij) - ric
                w    = fx_bar(il,ij) * pu(il,ij)
                if (crx(il,ij) > 1.0d0) then
                   do ix = isav, il-1
                      qtmp_bar(ix,ij) = qtmp_bar(ix,ij) + w
                   end do
                else if (crx(il,ij) < -1.0d0) then
                   do ix = il, isav-1
                      qtmp_bar(ix,ij) = qtmp_bar(ix,ij) - w
                   end do
                end if
                qtmp_bar(iu,ij) = qtmp_bar(iu,ij) + rc*w
             end do
          end if
       end do
    else
       ! TODO: IORD>1 (2nd-order van Leer / PPM Fxppm) adjoint deferred.
       write(6,*) 'Xtp_Adj: only IORD=1 supported; got iord=', iord
    end if

    ! reverse qtmp fill -> qqv_bar
    do ij = julo, jhi
       do il = 1, i2
          qqv_bar(il,ij) = qqv_bar(il,ij) + qtmp_bar(il,ij)
       end do
       do il = -i2/3, 0
          qqv_bar(i2+il,ij) = qqv_bar(i2+il,ij) + qtmp_bar(il,ij)
       end do
       do il = i2+1, i2+i2/3
          qqv_bar(il-i2,ij) = qqv_bar(il-i2,ij) + qtmp_bar(il,ij)
       end do
    end do
  END SUBROUTINE Xtp_Adj

!------------------------------------------------------------------------------
  SUBROUTINE Do_Ytp_Pole_Sum_Adj( geofac_pc, dq1_bar, qqv_bar, I1_GL, I2_GL, &
                                  JU1_GL, J2_GL, J1P, J2P, ILO, IHI, JULO, &
                                  JHI, I1, I2, JU1, J2 )
!
! Transpose of Do_Ytp_Pole_Sum.  dq1_bar is INOUT (pole rows transformed to
! the pre-overwrite adjoint); qqv_bar accumulates the sumsp/sumnp scatter.
!
    INTEGER, INTENT(IN) :: I1_GL, I2_GL, JU1_GL, J2_GL, J1P, J2P
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, I1, I2, JU1, J2
    REAL*8,  INTENT(IN)    :: geofac_pc
    REAL*8,  INTENT(INOUT) :: dq1_bar(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(INOUT) :: qqv_bar(ILO:IHI, JULO:JHI)
    INTEGER :: il
    REAL*8  :: ri2, dq_sp_bar, dq_np_bar, sumsp_bar, sumnp_bar

    ri2 = i2_gl

    ! S pole: dq_sp = dqik(1) - (sumsp/ri2)*geofac_pc
    dq_sp_bar = 0.0d0
    do il = i1, i2
       dq_sp_bar = dq_sp_bar + dq1_bar(il,ju1)
    end do
    if (j1p /= ju1_gl+1) then
       do il = i1, i2
          dq_sp_bar = dq_sp_bar + dq1_bar(il,ju1+1)
       end do
    end if
    sumsp_bar = -dq_sp_bar * geofac_pc / ri2
    do il = i1, i2
       qqv_bar(il,j1p) = qqv_bar(il,j1p) + sumsp_bar
    end do

    ! N pole: dq_np = dqik(2) + (sumnp/ri2)*geofac_pc
    dq_np_bar = 0.0d0
    do il = i1, i2
       dq_np_bar = dq_np_bar + dq1_bar(il,j2)
    end do
    if (j1p /= ju1_gl+1) then
       do il = i1, i2
          dq_np_bar = dq_np_bar + dq1_bar(il,j2-1)
       end do
    end if
    sumnp_bar = dq_np_bar * geofac_pc / ri2
    do il = i1, i2
       qqv_bar(il,j2p+1) = qqv_bar(il,j2p+1) + sumnp_bar
    end do

    ! dq1 pole rows were OVERWRITTEN; only dqik sources (i1,ju1)/(i1,j2)
    ! survive (when i1==i1_gl).
    do il = i1, i2
       dq1_bar(il,ju1) = 0.0d0
       dq1_bar(il,j2)  = 0.0d0
    end do
    if (i1 == i1_gl) then
       dq1_bar(i1,ju1) = dq_sp_bar
       dq1_bar(i1,j2)  = dq_np_bar
    end if
    if (j1p /= ju1_gl+1) then
       do il = i1, i2
          dq1_bar(il,ju1+1) = 0.0d0
          dq1_bar(il,j2-1)  = 0.0d0
       end do
    end if
  END SUBROUTINE Do_Ytp_Pole_Sum_Adj

!------------------------------------------------------------------------------
  SUBROUTINE Ytp_Adj( jlmt, geofac_pc, geofac, cry, dq1_bar, qqu_bar, ymass, &
                      J1P, J2P, I1_GL, I2_GL, JU1_GL, J2_GL, ilong, ILO, IHI, &
                      JULO, JHI, I1, I2, JU1, J2, jord )
!
! Transpose of Ytp for JORD==1.  qqv is OVERWRITTEN in forward (upwind copy),
! so this adjoint produces ONLY qqu_bar (no qqv_bar).  dq1_bar is INOUT:
! the pole rows are transformed by Do_Ytp_Pole_Sum_Adj.  TODO: JORD>1.
!
    INTEGER, INTENT(IN) :: jlmt, jord, ilong
    INTEGER, INTENT(IN) :: J1P, J2P, I1_GL, I2_GL, JU1_GL, J2_GL
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, I1, I2, JU1, J2
    REAL*8,  INTENT(IN)    :: geofac_pc
    REAL*8,  INTENT(IN)    :: geofac(JU1_GL:J2_GL)
    REAL*8,  INTENT(IN)    :: cry(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(IN)    :: ymass(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(INOUT) :: dq1_bar(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(INOUT) :: qqu_bar(ILO:IHI, JULO:JHI)
    INTEGER :: il, ij, jv
    REAL*8  :: rj1p
    REAL*8  :: qqv_bar(ilo:ihi, julo:jhi)

    qqv_bar(:,:) = 0.0d0
    rj1p = j1p

    if (jord == 1) then
       ! (0) reverse Do_Ytp_Pole_Sum
       call Do_Ytp_Pole_Sum_Adj( geofac_pc, dq1_bar, qqv_bar, i1_gl, i2_gl, &
            ju1_gl, j2_gl, j1p, j2p, ilo, ihi, julo, jhi, i1, i2, ju1, j2 )

       ! (1) reverse divergence: dq1(il,ij) += (qqv(il,ij)-qqv(il,ij+1))*geofac(ij)
       do ij = j1p, j2p
          do il = i1, i2
             qqv_bar(il,ij)   = qqv_bar(il,ij)   + dq1_bar(il,ij)*geofac(ij)
             qqv_bar(il,ij+1) = qqv_bar(il,ij+1) - dq1_bar(il,ij)*geofac(ij)
          end do
       end do

       ! (2) reverse qqv *= ymass
       do ij = j1p, j2p+1
          do il = i1, i2
             qqv_bar(il,ij) = qqv_bar(il,ij) * ymass(il,ij)
          end do
       end do

       ! (3) reverse upwind qqv(il,ij) = qqu(il,jv)
       do ij = j1p, j2p+1
          do il = i1, i2
             jv = rj1p - cry(il,ij)
             qqu_bar(il,jv) = qqu_bar(il,jv) + qqv_bar(il,ij)
          end do
       end do
    else
       ! TODO: JORD>1 (Ymist/Fyppm PPM) adjoint deferred.
       write(6,*) 'Ytp_Adj: only JORD=1 supported; got jord=', jord
    end if
  END SUBROUTINE Ytp_Adj

!------------------------------------------------------------------------------
  SUBROUTINE Fzppm_Adj_PPM( klmt, delp1, wz, qq1, dq1_bar, qq1_bar, J1P, JU1_GL, &
                            J2_GL, ILO, IHI, JULO, JHI, ILONG, IVERT, I1, I2, &
                            JU1, J2, K1, K2 )
!
! True discrete transpose of the VERTICAL PPM operator (Fzppm) with a FROZEN
! limiter.  The forward Fzppm is ALWAYS PPM (no first-order branch; klmt =
! Max(KORD-3,0)).  We replay the PPM reconstruction from qq1 (= q_adv, the
! forward tracer) to freeze every Min/Sign/comparison decision, then scatter
! dq1_bar back to qq1_bar exactly.
!
!   dq1_bar : INPUT  (read-only)
!   qq1     : INPUT  (forward tracer q_adv, freezes the limiter branches)
!   qq1_bar : OUTPUT (accumulates on input)
!
! This version handles klmt <= 2 with lmt = 0 (full monotonicity, the
! KORD=1 and KORD=3 default).  TODO: lmt=1,2 (klmt=1,2) and klmt=4 (Huynh).
!
    INTEGER, INTENT(IN) :: klmt, J1P, JU1_GL, J2_GL
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, ILONG, IVERT
    INTEGER, INTENT(IN) :: I1, I2, JU1, J2, K1, K2
    REAL*8,  INTENT(IN)  :: delp1(ILO:IHI, JULO:JHI, K1:K2)
    REAL*8,  INTENT(IN)  :: wz(I1:I2, JU1:J2, K1:K2)
    REAL*8,  INTENT(IN)  :: qq1(ILO:IHI, JULO:JHI, K1:K2)
    REAL*8,  INTENT(IN)  :: dq1_bar(ILO:IHI, JULO:JHI, K1:K2)
    REAL*8,  INTENT(OUT) :: qq1_bar(ILO:IHI, JULO:JHI, K1:K2)
!
    INTEGER :: il, ij, ik, k1p1, k1p2, k2m1, k2m2
    INTEGER :: iqmax, iqmin
    REAL*8  :: r13, r23, a1, a2, aa, bb, c0, c1, c2, cm, cp, fac1, fac2
    REAL*8  :: da1, da2, a6da
    REAL*8  :: q1v, q2v, q3v, qmax, qmin, tmp, w
    REAL*8  :: fac1_bar, aa_bar, bb_bar, c1_bar, v1_bar
    REAL*8  :: tmp_bar, qmax_bar, qmin_bar
    LOGICAL :: al1_zeroed(I1:I2), ar2_zeroed(I1:I2)
    ! forward intermediates (recomputed)
    REAL*8  :: dpi(I1:I2, JU1:J2, K1:K2)
    REAL*8  :: dc(I1:I2, JU1:J2, K1:K2)
    REAL*8  :: dpi_bar(I1:I2, JU1:J2, K1:K2)
    REAL*8  :: dc_bar(I1:I2, JU1:J2, K1:K2)
    ! per-ij slices
    REAL*8  :: dca(I1:I2, K1:K2), wza(I1:I2, K1:K2)
    REAL*8  :: dlp1a(I1:I2, K1:K2), qq1a(I1:I2, K1:K2)
    REAL*8  :: al(I1:I2, K1:K2), ar(I1:I2, K1:K2), a6(I1:I2, K1:K2)
    REAL*8  :: dca_pre(I1:I2, K1:K2)   ! dca value BEFORE the flux overwrites
    REAL*8  :: al0(I1:I2, K1:K2), ar0(I1:I2, K1:K2), a60(I1:I2, K1:K2)
    ! bar arrays
    REAL*8  :: al_bar(I1:I2, K1:K2), ar_bar(I1:I2, K1:K2)
    REAL*8  :: a6_bar(I1:I2, K1:K2), qq1a_bar(I1:I2, K1:K2)
    REAL*8  :: dca_bar(I1:I2, K1:K2)

    k1p1 = k1 + 1
    k1p2 = k1 + 2
    k2m1 = k2 - 1
    k2m2 = k2 - 2
    r13  = 1.0d0 / 3.0d0
    r23  = 2.0d0 / 3.0d0

    qq1_bar(:,:,:) = 0.0d0
    dpi_bar(:,:,:) = 0.0d0
    dc_bar(:,:,:)  = 0.0d0

!   ------------------------------------------------------------------
!   Forward recompute: dpi and dc (monotone slope), identical to Fzppm.
!   ------------------------------------------------------------------
    do ik = k1, k2m1
       dpi(:,:,ik) = qq1(i1:i2,ju1:j2,ik+1) - qq1(i1:i2,ju1:j2,ik)
    end do

    do ik = k1p1, k2m1
       do ij = ju1, j2
          do il = i1, i2
             c0 = delp1(il,ij,ik) / &
                  (delp1(il,ij,ik-1) + delp1(il,ij,ik) + delp1(il,ij,ik+1))
             c1 = (delp1(il,ij,ik-1) + 0.5d0*delp1(il,ij,ik)) / &
                  (delp1(il,ij,ik+1) + delp1(il,ij,ik))
             c2 = (delp1(il,ij,ik+1) + 0.5d0*delp1(il,ij,ik)) / &
                  (delp1(il,ij,ik-1) + delp1(il,ij,ik))
             tmp = c0*(c1*dpi(il,ij,ik) + c2*dpi(il,ij,ik-1))
             qmax = Max(qq1(il,ij,ik-1), qq1(il,ij,ik), qq1(il,ij,ik+1)) - &
                    qq1(il,ij,ik)
             qmin = qq1(il,ij,ik) - Min(qq1(il,ij,ik-1), qq1(il,ij,ik), &
                    qq1(il,ij,ik+1))
             dc(il,ij,ik) = Sign(Min(Abs(tmp), qmax, qmin), tmp)
          end do
       end do
    end do

!   ------------------------------------------------------------------
!   Reverse sweep, per latitude (skip the same rows as forward Fzppm).
!   ------------------------------------------------------------------
    ijloop: do ij = ju1, j2

       if (((ij == ju1_gl+1) .or. (ij == j2_gl-1)) .and. &
            (j1p /= ju1_gl+1)) cycle ijloop

       ! --- copy slices ---
       dca(:,:)   = dc(:,ij,:)
       wza(:,:)   = wz(:,ij,:)
       dlp1a(:,:) = delp1(:,ij,:)
       qq1a(:,:)  = qq1(:,ij,:)

       ! --- top edge (recompute) ---
       do il = i1, i2
          fac1 = dpi(il,ij,k1p1) - &
                 dpi(il,ij,k1)*(dlp1a(il,k1p1)+dlp1a(il,k1p2))/ &
                 (dlp1a(il,k1)+dlp1a(il,k1p1))
          fac2 = (dlp1a(il,k1p1)+dlp1a(il,k1p2))* &
                 (dlp1a(il,k1)+dlp1a(il,k1p1)+dlp1a(il,k1p2))
          aa = 3.0d0*fac1/fac2
          bb = 2.0d0*dpi(il,ij,k1)/(dlp1a(il,k1)+dlp1a(il,k1p1)) - &
               r23*aa*(2.0d0*dlp1a(il,k1)+dlp1a(il,k1p1))
          al(il,k1) = qq1a(il,k1) - dlp1a(il,k1)* &
               (r13*aa*dlp1a(il,k1)+0.5d0*bb)
          al(il,k1p1) = dlp1a(il,k1)*(aa*dlp1a(il,k1)+bb) + al(il,k1)
          al1_zeroed(il) = (qq1a(il,k1)*al(il,k1) <= 0.0d0)
          if (al1_zeroed(il)) then
             al(il,k1) = 0.0d0
             dca(il,k1) = 0.0d0
          else
             dca(il,k1) = qq1a(il,k1) - al(il,k1)
          end if
       end do

       ! --- bottom (recompute) ---
       do il = i1, i2
          fac1 = dpi(il,ij,k2m1)*dlp1a(il,k2)*dlp1a(il,k2)/ &
                 ((dlp1a(il,k2)+dlp1a(il,k2m1))* &
                  (2.0d0*dlp1a(il,k2)+dlp1a(il,k2m1)))
          ar(il,k2) = qq1a(il,k2) + fac1
          al(il,k2) = qq1a(il,k2) - (fac1+fac1)
          ar2_zeroed(il) = (qq1a(il,k2)*ar(il,k2) <= 0.0d0)
          if (ar2_zeroed(il)) ar(il,k2) = 0.0d0
          dca(il,k2) = ar(il,k2) - qq1a(il,k2)
       end do

       ! --- interior 4th-order (recompute) ---
       do ik = k1p2, k2m1
          do il = i1, i2
             c1 = dpi(il,ij,ik-1)*dlp1a(il,ik-1)/ &
                  (dlp1a(il,ik-1)+dlp1a(il,ik))
             c2 = 2.0d0/(dlp1a(il,ik-2)+dlp1a(il,ik-1)+ &
                  dlp1a(il,ik)+dlp1a(il,ik+1))
             a1 = (dlp1a(il,ik-2)+dlp1a(il,ik-1))/ &
                  (2.0d0*dlp1a(il,ik-1)+dlp1a(il,ik))
             a2 = (dlp1a(il,ik)+dlp1a(il,ik+1))/ &
                  (2.0d0*dlp1a(il,ik)+dlp1a(il,ik-1))
             al(il,ik) = qq1a(il,ik-1) + c1 + c2* &
                  (dlp1a(il,ik)*(c1*(a1-a2)+a2*dca(il,ik-1)) - &
                  dlp1a(il,ik-1)*a1*dca(il,ik))
          end do
       end do

       ! --- ar(ik) = al(ik+1) (recompute) ---
       do ik = k1, k2m1
          do il = i1, i2
             ar(il,ik) = al(il,ik+1)
          end do
       end do

       ! --- a6 (recompute, all layers) ---
       do ik = k1, k2
          do il = i1, i2
             a6(il,ik) = 3.0d0*(2.0d0*qq1a(il,ik) - al(il,ik) - ar(il,ik))
          end do
       end do

       ! --- SAVE pre-Lmtppm state (for the frozen reverse) ---
       al0(:,:)  = al(:,:)
       ar0(:,:)  = ar(:,:)
       a60(:,:)  = a6(:,:)
       dca_pre(:,:) = dca(:,:)

       ! --- apply forward Lmtppm (lmt=0), in place ---
       !     top & bottom 2 layers: lmt = 0
       do ik = k1, k1p1
          do il = i1, i2
             if (dca(il,ik) == 0.0d0) then
                a6(il,ik) = 0.0d0
                al(il,ik) = qq1a(il,ik)
                ar(il,ik) = qq1a(il,ik)
             else
                da1  = ar(il,ik) - al(il,ik)
                da2  = da1*da1
                a6da = a6(il,ik)*da1
                if (a6da < -da2) then
                   a6(il,ik) = 3.0d0*(al(il,ik) - qq1a(il,ik))
                   ar(il,ik) = al(il,ik) - a6(il,ik)
                else if (a6da > da2) then
                   a6(il,ik) = 3.0d0*(ar(il,ik) - qq1a(il,ik))
                   al(il,ik) = ar(il,ik) - a6(il,ik)
                end if
             end if
          end do
       end do
       do ik = k2m1, k2
          do il = i1, i2
             if (dca(il,ik) == 0.0d0) then
                a6(il,ik) = 0.0d0
                al(il,ik) = qq1a(il,ik)
                ar(il,ik) = qq1a(il,ik)
             else
                da1  = ar(il,ik) - al(il,ik)
                da2  = da1*da1
                a6da = a6(il,ik)*da1
                if (a6da < -da2) then
                   a6(il,ik) = 3.0d0*(al(il,ik) - qq1a(il,ik))
                   ar(il,ik) = al(il,ik) - a6(il,ik)
                else if (a6da > da2) then
                   a6(il,ik) = 3.0d0*(ar(il,ik) - qq1a(il,ik))
                   al(il,ik) = ar(il,ik) - a6(il,ik)
                end if
             end if
          end do
       end do
       !     interior: lmt = klmt (klmt=0 for KORD=1/3 -> lmt=0)
       if (klmt <= 2) then
          do ik = k1p2, k2m2
             do il = i1, i2
                if (dca(il,ik) == 0.0d0) then
                   a6(il,ik) = 0.0d0
                   al(il,ik) = qq1a(il,ik)
                   ar(il,ik) = qq1a(il,ik)
                else
                   da1  = ar(il,ik) - al(il,ik)
                   da2  = da1*da1
                   a6da = a6(il,ik)*da1
                   if (a6da < -da2) then
                      a6(il,ik) = 3.0d0*(al(il,ik) - qq1a(il,ik))
                      ar(il,ik) = al(il,ik) - a6(il,ik)
                   else if (a6da > da2) then
                      a6(il,ik) = 3.0d0*(ar(il,ik) - qq1a(il,ik))
                      al(il,ik) = ar(il,ik) - a6(il,ik)
                   end if
                end if
             end do
          end do
       else
          ! TODO: klmt == 4 (Huynh) and lmt=1,2 for klmt=1,2.
       end if

       ! --- reverse divergence -> flux bars (dca_bar) ---
       dca_bar(:,:) = 0.0d0
       do il = i1, i2
          dca_bar(il,k1p1) = dca_bar(il,k1p1) - dq1_bar(il,ij,k1)
          dca_bar(il,k2)   = dca_bar(il,k2)   + dq1_bar(il,ij,k2)
       end do
       do ik = k1p1, k2m1
          do il = i1, i2
             dca_bar(il,ik)   = dca_bar(il,ik)   + dq1_bar(il,ij,ik)
             dca_bar(il,ik+1) = dca_bar(il,ik+1) - dq1_bar(il,ij,ik)
          end do
       end do

       ! --- reverse flux: dca(ik+1) = wza(ik)*edge -> al/ar/a6 bars ---
       al_bar(:,:)  = 0.0d0
       ar_bar(:,:)  = 0.0d0
       a6_bar(:,:)  = 0.0d0
       qq1a_bar(:,:) = 0.0d0
       do ik = k1, k2m1
          do il = i1, i2
             w = dca_bar(il,ik+1) * wza(il,ik)     ! reverse dca *= wza
             if (wza(il,ik) > 0.0d0) then
                cm = wza(il,ik)/dlp1a(il,ik)
                ar_bar(il,ik) = ar_bar(il,ik) + (1.0d0 - 0.5d0*cm)*w
                al_bar(il,ik) = al_bar(il,ik) + (0.5d0*cm)*w
                a6_bar(il,ik) = a6_bar(il,ik) + &
                     (0.5d0*cm*(1.0d0 - r23*cm))*w
             else
                cp = wza(il,ik)/dlp1a(il,ik+1)
                al_bar(il,ik+1) = al_bar(il,ik+1) + (1.0d0 + 0.5d0*cp)*w
                ar_bar(il,ik+1) = ar_bar(il,ik+1) - (0.5d0*cp)*w
                a6_bar(il,ik+1) = a6_bar(il,ik+1) - &
                     (0.5d0*cp*(1.0d0 + r23*cp))*w
             end if
          end do
       end do

       ! --- reverse Lmtppm (lmt=0) using pre-Lmtppm al0/ar0/a60 + dca_pre ---
       call Lmtppm_Adj( i2-i1+1, 0, a60(:,k1),  al0(:,k1),  ar0(:,k1),  &
            dca_pre(:,k1),  qq1a(:,k1),  a6_bar(:,k1),  al_bar(:,k1),  &
            ar_bar(:,k1),  qq1a_bar(:,k1) )
       call Lmtppm_Adj( i2-i1+1, 0, a60(:,k1p1), al0(:,k1p1), ar0(:,k1p1), &
            dca_pre(:,k1p1), qq1a(:,k1p1), a6_bar(:,k1p1), al_bar(:,k1p1), &
            ar_bar(:,k1p1), qq1a_bar(:,k1p1) )
       call Lmtppm_Adj( i2-i1+1, 0, a60(:,k2m1), al0(:,k2m1), ar0(:,k2m1), &
            dca_pre(:,k2m1), qq1a(:,k2m1), a6_bar(:,k2m1), al_bar(:,k2m1), &
            ar_bar(:,k2m1), qq1a_bar(:,k2m1) )
       call Lmtppm_Adj( i2-i1+1, 0, a60(:,k2),  al0(:,k2),  ar0(:,k2),  &
            dca_pre(:,k2),  qq1a(:,k2),  a6_bar(:,k2),  al_bar(:,k2),  &
            ar_bar(:,k2),  qq1a_bar(:,k2) )
       if (klmt <= 2) then
          do ik = k1p2, k2m2
             call Lmtppm_Adj( i2-i1+1, 0, a60(:,ik), al0(:,ik), ar0(:,ik), &
                  dca_pre(:,ik), qq1a(:,ik), a6_bar(:,ik), al_bar(:,ik), &
                  ar_bar(:,ik), qq1a_bar(:,ik) )
          end do
       end if

       ! --- reverse a6 = 3*(2*qq1a - al - ar) ---
       do ik = k1, k2
          do il = i1, i2
             w = a6_bar(il,ik)
             qq1a_bar(il,ik) = qq1a_bar(il,ik) + 6.0d0*w
             al_bar(il,ik)   = al_bar(il,ik)   - 3.0d0*w
             ar_bar(il,ik)   = ar_bar(il,ik)   - 3.0d0*w
          end do
       end do

       ! --- reverse ar(ik) = al(ik+1) ---
       do ik = k1, k2m1
          do il = i1, i2
             al_bar(il,ik+1) = al_bar(il,ik+1) + ar_bar(il,ik)
          end do
       end do

       ! --- reverse interior 4th-order ---
       do ik = k2m1, k1p2, -1
          do il = i1, i2
             c1 = dpi(il,ij,ik-1)*dlp1a(il,ik-1)/ &
                  (dlp1a(il,ik-1)+dlp1a(il,ik))
             c2 = 2.0d0/(dlp1a(il,ik-2)+dlp1a(il,ik-1)+ &
                  dlp1a(il,ik)+dlp1a(il,ik+1))
             a1 = (dlp1a(il,ik-2)+dlp1a(il,ik-1))/ &
                  (2.0d0*dlp1a(il,ik-1)+dlp1a(il,ik))
             a2 = (dlp1a(il,ik)+dlp1a(il,ik+1))/ &
                  (2.0d0*dlp1a(il,ik)+dlp1a(il,ik-1))
             w = al_bar(il,ik)
             qq1a_bar(il,ik-1) = qq1a_bar(il,ik-1) + w
             ! inner = dlp1a(ik)*c1*(a1-a2) + dlp1a(ik)*a2*dca(ik-1)
             !         - dlp1a(ik-1)*a1*dca(ik);  term2 = c2*inner
             w = c2*w
             c1_bar = dlp1a(il,ik)*(a1-a2)*w
             dc_bar(il,ij,ik-1) = dc_bar(il,ij,ik-1) + &
                  dlp1a(il,ik)*a2*w
             dc_bar(il,ij,ik) = dc_bar(il,ij,ik) - &
                  dlp1a(il,ik-1)*a1*w
             ! c1 = dpi(ik-1)*dlp1a(ik-1)/(dlp1a(ik-1)+dlp1a(ik)):
             !   total c1_bar = (from term1 w) + (from inner c1_bar)
             c1_bar = c1_bar + al_bar(il,ik)
             dpi_bar(il,ij,ik-1) = dpi_bar(il,ij,ik-1) + &
                  c1_bar*dlp1a(il,ik-1)/(dlp1a(il,ik-1)+dlp1a(il,ik))
          end do
       end do

       ! --- reverse bottom ---
       do il = i1, i2
          fac1 = dpi(il,ij,k2m1)*dlp1a(il,k2)*dlp1a(il,k2)/ &
                 ((dlp1a(il,k2)+dlp1a(il,k2m1))* &
                  (2.0d0*dlp1a(il,k2)+dlp1a(il,k2m1)))
          ! reverse al(k2) = qq1a(k2) - 2*fac1
          fac1_bar = -2.0d0*al_bar(il,k2)
          qq1a_bar(il,k2) = qq1a_bar(il,k2) + al_bar(il,k2)
          ! reverse ar(k2) = qq1a(k2) + fac1, GUARDED by the sign-check:
          ! if ar2_zeroed, ar(k2) was overwritten to 0 and the old value
          ! (qq1a+fac1) is dead, so ar_bar(k2) does NOT scatter back.
          if (.not. ar2_zeroed(il)) then
             fac1_bar = fac1_bar + ar_bar(il,k2)
             qq1a_bar(il,k2) = qq1a_bar(il,k2) + ar_bar(il,k2)
          end if
          dpi_bar(il,ij,k2m1) = dpi_bar(il,ij,k2m1) + &
               fac1_bar*dlp1a(il,k2)*dlp1a(il,k2)/ &
               ((dlp1a(il,k2)+dlp1a(il,k2m1))* &
               (2.0d0*dlp1a(il,k2)+dlp1a(il,k2m1)))
       end do

       ! --- reverse top ---
       do il = i1, i2
          fac1 = dpi(il,ij,k1p1) - &
                 dpi(il,ij,k1)*(dlp1a(il,k1p1)+dlp1a(il,k1p2))/ &
                 (dlp1a(il,k1)+dlp1a(il,k1p1))
          fac2 = (dlp1a(il,k1p1)+dlp1a(il,k1p2))* &
                 (dlp1a(il,k1)+dlp1a(il,k1p1)+dlp1a(il,k1p2))
          aa = 3.0d0*fac1/fac2
          bb = 2.0d0*dpi(il,ij,k1)/(dlp1a(il,k1)+dlp1a(il,k1p1)) - &
               r23*aa*(2.0d0*dlp1a(il,k1)+dlp1a(il,k1p1))
          ! reverse al(k1p1) = dlp1a(k1)*(aa*dlp1a(k1)+bb) + al(k1)=v1
          w = al_bar(il,k1p1)
          v1_bar = w
          aa_bar = dlp1a(il,k1)*dlp1a(il,k1)*w
          bb_bar = dlp1a(il,k1)*w
          ! reverse sign-check overwrite al(k1)=v1 -> v2: if NOT zeroed,
          ! v2_bar (=al_bar(k1)) flows to v1; if zeroed, v1 is dead and
          ! v2_bar drops.
          if (.not. al1_zeroed(il)) then
             v1_bar = v1_bar + al_bar(il,k1)
          end if
          ! reverse al(k1)=v1 = qq1a(k1) - dlp1a(k1)*(r13*aa*dlp1a(k1)+0.5*bb)
          w = v1_bar
          qq1a_bar(il,k1) = qq1a_bar(il,k1) + w
          aa_bar = aa_bar - dlp1a(il,k1)*r13*dlp1a(il,k1)*w
          bb_bar = bb_bar - dlp1a(il,k1)*0.5d0*w
          ! reverse bb = 2*dpi(k1)/(dlp1a(k1)+dlp1a(k1p1))
          !             - r23*aa*(2*dlp1a(k1)+dlp1a(k1p1))
          dpi_bar(il,ij,k1) = dpi_bar(il,ij,k1) + &
               2.0d0/(dlp1a(il,k1)+dlp1a(il,k1p1))*bb_bar
          aa_bar = aa_bar - r23*(2.0d0*dlp1a(il,k1)+dlp1a(il,k1p1))*bb_bar
          ! reverse aa = 3*fac1/fac2
          fac1_bar = 3.0d0/fac2*aa_bar
          ! reverse fac1 = dpi(k1p1) - dpi(k1)*(dlp1a(k1p1)+dlp1a(k1p2))/
          !                                (dlp1a(k1)+dlp1a(k1p1))
          dpi_bar(il,ij,k1p1) = dpi_bar(il,ij,k1p1) + fac1_bar
          dpi_bar(il,ij,k1) = dpi_bar(il,ij,k1) - &
               (dlp1a(il,k1p1)+dlp1a(il,k1p2))/ &
               (dlp1a(il,k1)+dlp1a(il,k1p1))*fac1_bar
       end do

       ! --- accumulate qq1a_bar -> qq1_bar (this column) ---
       do ik = k1, k2
          do il = i1, i2
             qq1_bar(il,ij,ik) = qq1_bar(il,ij,ik) + qq1a_bar(il,ik)
          end do
       end do

    end do ijloop

!   ------------------------------------------------------------------
!   Reverse dc (monotone slope) -> dpi_bar + qq1_bar.
!   ------------------------------------------------------------------
    do ik = k2m1, k1p1, -1
       do ij = ju1, j2
          do il = i1, i2
             c0 = delp1(il,ij,ik)/ &
                  (delp1(il,ij,ik-1)+delp1(il,ij,ik)+delp1(il,ij,ik+1))
             c1 = (delp1(il,ij,ik-1)+0.5d0*delp1(il,ij,ik))/ &
                  (delp1(il,ij,ik+1)+delp1(il,ij,ik))
             c2 = (delp1(il,ij,ik+1)+0.5d0*delp1(il,ij,ik))/ &
                  (delp1(il,ij,ik-1)+delp1(il,ij,ik))
             tmp = c0*(c1*dpi(il,ij,ik) + c2*dpi(il,ij,ik-1))
             q1v = qq1(il,ij,ik-1); q2v = qq1(il,ij,ik); q3v = qq1(il,ij,ik+1)
             qmax = Max(q1v, q2v, q3v) - q2v
             qmin = q2v - Min(q1v, q2v, q3v)
             w = dc_bar(il,ij,ik)
             if (w == 0.0d0) cycle
             ! dc = Sign(Min(Abs(tmp),qmax,qmin), tmp)
             tmp_bar = 0.0d0
             qmax_bar = 0.0d0
             qmin_bar = 0.0d0
             if (tmp > 0.0d0) then
                if ((tmp <= qmax) .and. (tmp <= qmin)) then
                   tmp_bar = w
                else if ((qmax <= tmp) .and. (qmax <= qmin)) then
                   qmax_bar = w
                else
                   qmin_bar = w
                end if
             else if (tmp < 0.0d0) then
                if ((-tmp <= qmax) .and. (-tmp <= qmin)) then
                   tmp_bar = w
                else if ((qmax <= -tmp) .and. (qmax <= qmin)) then
                   qmax_bar = -w
                else
                   qmin_bar = -w
                end if
             end if
             ! reverse tmp = c0*(c1*dpi(ik)+c2*dpi(ik-1))
             dpi_bar(il,ij,ik)   = dpi_bar(il,ij,ik)   + c0*c1*tmp_bar
             dpi_bar(il,ij,ik-1) = dpi_bar(il,ij,ik-1) + c0*c2*tmp_bar
             ! reverse qmax = max(q1,q2,q3)-q2  and  qmin = q2-min(q1,q2,q3)
             if (qmax_bar /= 0.0d0) then
                if ((q1v >= q2v) .and. (q1v >= q3v)) then
                   iqmax = ik-1
                else if ((q3v >= q1v) .and. (q3v >= q2v)) then
                   iqmax = ik+1
                else
                   iqmax = ik
                end if
                qq1_bar(il,ij,iqmax) = qq1_bar(il,ij,iqmax) + qmax_bar
                qq1_bar(il,ij,ik)    = qq1_bar(il,ij,ik)    - qmax_bar
             end if
             if (qmin_bar /= 0.0d0) then
                if ((q1v <= q2v) .and. (q1v <= q3v)) then
                   iqmin = ik-1
                else if ((q3v <= q1v) .and. (q3v <= q2v)) then
                   iqmin = ik+1
                else
                   iqmin = ik
                end if
                qq1_bar(il,ij,ik)    = qq1_bar(il,ij,ik)    + qmin_bar
                qq1_bar(il,ij,iqmin) = qq1_bar(il,ij,iqmin) - qmin_bar
             end if
          end do
       end do
    end do

!   ------------------------------------------------------------------
!   Reverse dpi = qq1(ik+1) - qq1(ik).
!   ------------------------------------------------------------------
    do ik = k1, k2m1
       do ij = ju1, j2
          do il = i1, i2
             qq1_bar(il,ij,ik+1) = qq1_bar(il,ij,ik+1) + dpi_bar(il,ij,ik)
             qq1_bar(il,ij,ik)   = qq1_bar(il,ij,ik)   - dpi_bar(il,ij,ik)
          end do
       end do
    end do

  END SUBROUTINE Fzppm_Adj_PPM

!------------------------------------------------------------------------------
  SUBROUTINE Fzppm_Adj_Lin( wz, dq1_bar, qq1_bar, J1P, JU1_GL, J2_GL, ILO, IHI, &
                             JULO, JHI, I1, I2, JU1, J2, K1, K2 )
!
! True discrete transpose of the LINEAR first-order upwind vertical transport.
! This is the degenerate (no-limiter) limit of the forward Fzppm, used as the
! vertical adjoint for non-CO2 tracers (iq /= 44/45) whose forward tracer is
! not taped (so the PPM limiter cannot be frozen).  The forward operator is:
!
!   fz(K1) = 0
!   do ik = K1, K2-1
!      if (wz(ik) > 0) then  fz(ik+1) = wz(ik) * q(ik)     ! upwind from below
!      else                  fz(ik+1) = wz(ik) * q(ik+1)   ! upwind from above
!   end do
!   fz(K2+1) = 0
!   do ik = K1, K2
!      dq1(ik) += fz(ik) - fz(ik+1)
!   end do
!
! where fz(ik) is the mass flux through the interface between layers ik-1 and
! ik (the "dca(ik)" of Fzppm).  The wz index pairing (fz(ik+1) uses wz(ik),
! wz>0 upwind from layer ik) matches Fzppm_Adj_PPM's reverse-flux
! `w = dca_bar(ik+1)*wza(ik)` convention exactly.
!
!   dq1_bar : INPUT  (read-only)
!   qq1_bar : OUTPUT (overwritten, then accumulated)
!
    INTEGER, INTENT(IN) :: J1P, JU1_GL, J2_GL
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, I1, I2, JU1, J2, K1, K2
    REAL*8,  INTENT(IN)  :: wz(I1:I2, JU1:J2, K1:K2)
    REAL*8,  INTENT(IN)  :: dq1_bar(ILO:IHI, JULO:JHI, K1:K2)
    REAL*8,  INTENT(OUT) :: qq1_bar(ILO:IHI, JULO:JHI, K1:K2)
!
    INTEGER :: il, ij, ik, k1p1, k2m1
    REAL*8  :: fz_bar(I1:I2, K1:K2+1)
    REAL*8  :: w

    k1p1 = K1 + 1
    k2m1 = K2 - 1

    qq1_bar(:,:,:) = 0.0d0

    ijloop: do ij = JU1, J2

       ! skip the same polar-adjacent rows the forward Fzppm skips
       if (((ij == JU1_GL+1) .or. (ij == J2_GL-1)) .and. &
            (J1P /= JU1_GL+1)) cycle ijloop

       fz_bar(:,:) = 0.0d0

       ! reverse divergence: dq1(ik) += fz(ik) - fz(ik+1)  =>
       !   fz_bar(ik) += dq1_bar(ik); fz_bar(ik+1) -= dq1_bar(ik)
       do il = I1, I2
          fz_bar(il,k1p1) = fz_bar(il,k1p1) - dq1_bar(il,ij,K1)
          fz_bar(il,K2)   = fz_bar(il,K2)   + dq1_bar(il,ij,K2)
       end do
       do ik = k1p1, k2m1
          do il = I1, I2
             fz_bar(il,ik)   = fz_bar(il,ik)   + dq1_bar(il,ij,ik)
             fz_bar(il,ik+1) = fz_bar(il,ik+1) - dq1_bar(il,ij,ik)
          end do
       end do

       ! reverse flux (fz(ik+1) = wz(ik)*edge) + first-order upwind scatter
       do ik = K1, k2m1
          do il = I1, I2
             w = fz_bar(il,ik+1) * wz(il,ij,ik)
             if (wz(il,ij,ik) > 0.0d0) then
                qq1_bar(il,ij,ik)   = qq1_bar(il,ij,ik)   + w
             else
                qq1_bar(il,ij,ik+1) = qq1_bar(il,ij,ik+1) + w
             end if
          end do
       end do

    end do ijloop

  END SUBROUTINE Fzppm_Adj_Lin

!------------------------------------------------------------------------------
  SUBROUTINE Fzppm_Adj_RW( klmt, delp1, wz, dq1_bar, q_adv_bar, J1P, JU1_GL, &
                            J2_GL, ILO, IHI, JULO, JHI, I1, I2, JU1, J2, K1, K2 )
!
! Reverse-wind VERTICAL adjoint for non-CO2 (reactive) tracers.  Applies the
! FORWARD Fzppm (PPM reconstruction + forward +wz flux + divergence) directly
! to the adjoint field, reproducing the vertical behaviour of the original
! reverse-wind pseudo-adjoint (forward TPCORE_FVDAS with negated HORIZONTAL
! winds but UN-negated vertical +wz).  This is the DIFFUSIVE forward vertical
! transport: it damps the KPP chemical-adjoint instability, trading exactness
! (reactive tracers are approximate anyway) for stability.
!
!   dq1_bar   : INPUT  (adjoint mass, read-only)
!   q_adv_bar : OUTPUT (forward-vertically-transported adjoint mixing ratio)
!
! Forward model (per column, tracer space):
!   qq1 = dq1_bar / delp1                      (adjoint mixing ratio)
!   PPM-reconstruct qq1 -> al/ar/a6 (lmt = 0)
!   fz(ik+1) = wz(ik) * edge(interface ik/ik+1)   (forward upwind flux)
!   q_adv_bar(ik) = qq1(ik) + (fz(ik) - fz(ik+1)) / delp1(ik)
!                                             (fz(K1) = fz(K2+1) = 0)
!
! The wz convention (fz(ik+1) uses wz(ik); wz>0 upwind from layer ik, wz<0 from
! layer ik+1) and the PPM reconstruction are IDENTICAL to Fzppm_Adj_PPM; only
! the final divergence is applied FORWARD (in tracer space) instead of reversed.
!
    INTEGER, INTENT(IN) :: klmt, J1P, JU1_GL, J2_GL
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI, I1, I2, JU1, J2, K1, K2
    REAL*8,  INTENT(IN)  :: delp1(ILO:IHI, JULO:JHI, K1:K2)
    REAL*8,  INTENT(IN)  :: wz(I1:I2, JU1:J2, K1:K2)
    REAL*8,  INTENT(IN)  :: dq1_bar(ILO:IHI, JULO:JHI, K1:K2)
    REAL*8,  INTENT(OUT) :: q_adv_bar(ILO:IHI, JULO:JHI, K1:K2)
!
    INTEGER :: il, ij, ik, k1p1, k1p2, k2m1, k2m2
    REAL*8  :: r13, r23, a1, a2, aa, bb, c0, c1, c2, cm, cp, fac1, fac2
    REAL*8  :: da1, da2, a6da, qmax, qmin, tmp
    ! 3D forward intermediates
    REAL*8  :: dpi(I1:I2, JU1:J2, K1:K2)
    REAL*8  :: dc(I1:I2, JU1:J2, K1:K2)
    REAL*8  :: qq1(I1:I2, JU1:J2, K1:K2)
    ! per-ij slices
    REAL*8  :: dca(I1:I2, K1:K2), wza(I1:I2, K1:K2)
    REAL*8  :: dlp1a(I1:I2, K1:K2), qq1a(I1:I2, K1:K2)
    REAL*8  :: al(I1:I2, K1:K2), ar(I1:I2, K1:K2), a6(I1:I2, K1:K2)
    REAL*8  :: fz(I1:I2, K1:K2+1)
    LOGICAL :: al1_zeroed(I1:I2), ar2_zeroed(I1:I2)

    k1p1 = K1 + 1
    k1p2 = K1 + 2
    k2m1 = K2 - 1
    k2m2 = K2 - 2
    r13  = 1.0d0 / 3.0d0
    r23  = 2.0d0 / 3.0d0

    ! --- adjoint mixing ratio qq1 = dq1_bar / delp1 ---
    do ik = K1, K2
       do ij = JU1, J2
          do il = I1, I2
             qq1(il,ij,ik) = dq1_bar(il,ij,ik) / delp1(il,ij,ik)
          end do
       end do
    end do

    ! --- forward dpi and dc (monotone slope) ---
    do ik = K1, k2m1
       do ij = JU1, J2
          do il = I1, I2
             dpi(il,ij,ik) = qq1(il,ij,ik+1) - qq1(il,ij,ik)
          end do
       end do
    end do
    do ik = k1p1, k2m1
       do ij = JU1, J2
          do il = I1, I2
             c0 = delp1(il,ij,ik) / &
                  (delp1(il,ij,ik-1) + delp1(il,ij,ik) + delp1(il,ij,ik+1))
             c1 = (delp1(il,ij,ik-1) + 0.5d0*delp1(il,ij,ik)) / &
                  (delp1(il,ij,ik+1) + delp1(il,ij,ik))
             c2 = (delp1(il,ij,ik+1) + 0.5d0*delp1(il,ij,ik)) / &
                  (delp1(il,ij,ik-1) + delp1(il,ij,ik))
             tmp = c0*(c1*dpi(il,ij,ik) + c2*dpi(il,ij,ik-1))
             qmax = Max(qq1(il,ij,ik-1), qq1(il,ij,ik), qq1(il,ij,ik+1)) - &
                    qq1(il,ij,ik)
             qmin = qq1(il,ij,ik) - Min(qq1(il,ij,ik-1), qq1(il,ij,ik), &
                    qq1(il,ij,ik+1))
             dc(il,ij,ik) = Sign(Min(Abs(tmp), qmax, qmin), tmp)
          end do
       end do
    end do

    ! --- forward sweep, per latitude (skip the same rows as forward Fzppm) ---
    ijloop: do ij = JU1, J2

       if (((ij == JU1_GL+1) .or. (ij == J2_GL-1)) .and. &
            (J1P /= JU1_GL+1)) cycle ijloop

       ! copy slices  (NEGATED wz: reverse-wind vertical = forward PPM with -wz)
       dca(:,:)   = dc(:,ij,:)
       wza(:,:)   = -wz(:,ij,:)
       dlp1a(:,:) = delp1(:,ij,:)
       qq1a(:,:)  = qq1(:,ij,:)

       ! top edge
       do il = I1, I2
          fac1 = dpi(il,ij,k1p1) - &
                 dpi(il,ij,K1)*(dlp1a(il,k1p1)+dlp1a(il,k1p2))/ &
                 (dlp1a(il,K1)+dlp1a(il,k1p1))
          fac2 = (dlp1a(il,k1p1)+dlp1a(il,k1p2))* &
                 (dlp1a(il,K1)+dlp1a(il,k1p1)+dlp1a(il,k1p2))
          aa = 3.0d0*fac1/fac2
          bb = 2.0d0*dpi(il,ij,K1)/(dlp1a(il,K1)+dlp1a(il,k1p1)) - &
               r23*aa*(2.0d0*dlp1a(il,K1)+dlp1a(il,k1p1))
          al(il,K1) = qq1a(il,K1) - dlp1a(il,K1)* &
               (r13*aa*dlp1a(il,K1)+0.5d0*bb)
          al(il,k1p1) = dlp1a(il,K1)*(aa*dlp1a(il,K1)+bb) + al(il,K1)
          al1_zeroed(il) = (qq1a(il,K1)*al(il,K1) <= 0.0d0)
          if (al1_zeroed(il)) then
             al(il,K1) = 0.0d0
             dca(il,K1) = 0.0d0
          else
             dca(il,K1) = qq1a(il,K1) - al(il,K1)
          end if
       end do

       ! bottom
       do il = I1, I2
          fac1 = dpi(il,ij,k2m1)*dlp1a(il,K2)*dlp1a(il,K2)/ &
                 ((dlp1a(il,K2)+dlp1a(il,k2m1))* &
                  (2.0d0*dlp1a(il,K2)+dlp1a(il,k2m1)))
          ar(il,K2) = qq1a(il,K2) + fac1
          al(il,K2) = qq1a(il,K2) - (fac1+fac1)
          ar2_zeroed(il) = (qq1a(il,K2)*ar(il,K2) <= 0.0d0)
          if (ar2_zeroed(il)) ar(il,K2) = 0.0d0
          dca(il,K2) = ar(il,K2) - qq1a(il,K2)
       end do

       ! interior 4th-order
       do ik = k1p2, k2m1
          do il = I1, I2
             c1 = dpi(il,ij,ik-1)*dlp1a(il,ik-1)/ &
                  (dlp1a(il,ik-1)+dlp1a(il,ik))
             c2 = 2.0d0/(dlp1a(il,ik-2)+dlp1a(il,ik-1)+ &
                  dlp1a(il,ik)+dlp1a(il,ik+1))
             a1 = (dlp1a(il,ik-2)+dlp1a(il,ik-1))/ &
                  (2.0d0*dlp1a(il,ik-1)+dlp1a(il,ik))
             a2 = (dlp1a(il,ik)+dlp1a(il,ik+1))/ &
                  (2.0d0*dlp1a(il,ik)+dlp1a(il,ik-1))
             al(il,ik) = qq1a(il,ik-1) + c1 + c2* &
                  (dlp1a(il,ik)*(c1*(a1-a2)+a2*dca(il,ik-1)) - &
                  dlp1a(il,ik-1)*a1*dca(il,ik))
          end do
       end do

       ! ar(ik) = al(ik+1)
       do ik = K1, k2m1
          do il = I1, I2
             ar(il,ik) = al(il,ik+1)
          end do
       end do

       ! a6 (all layers)
       do ik = K1, K2
          do il = I1, I2
             a6(il,ik) = 3.0d0*(2.0d0*qq1a(il,ik) - al(il,ik) - ar(il,ik))
          end do
       end do

       ! forward Lmtppm (lmt = 0), in place: top & bottom 2 layers, interior
       do ik = K1, k1p1
          do il = I1, I2
             if (dca(il,ik) == 0.0d0) then
                a6(il,ik) = 0.0d0
                al(il,ik) = qq1a(il,ik)
                ar(il,ik) = qq1a(il,ik)
             else
                da1  = ar(il,ik) - al(il,ik)
                da2  = da1*da1
                a6da = a6(il,ik)*da1
                if (a6da < -da2) then
                   a6(il,ik) = 3.0d0*(al(il,ik) - qq1a(il,ik))
                   ar(il,ik) = al(il,ik) - a6(il,ik)
                else if (a6da > da2) then
                   a6(il,ik) = 3.0d0*(ar(il,ik) - qq1a(il,ik))
                   al(il,ik) = ar(il,ik) - a6(il,ik)
                end if
             end if
          end do
       end do
       do ik = k2m1, K2
          do il = I1, I2
             if (dca(il,ik) == 0.0d0) then
                a6(il,ik) = 0.0d0
                al(il,ik) = qq1a(il,ik)
                ar(il,ik) = qq1a(il,ik)
             else
                da1  = ar(il,ik) - al(il,ik)
                da2  = da1*da1
                a6da = a6(il,ik)*da1
                if (a6da < -da2) then
                   a6(il,ik) = 3.0d0*(al(il,ik) - qq1a(il,ik))
                   ar(il,ik) = al(il,ik) - a6(il,ik)
                else if (a6da > da2) then
                   a6(il,ik) = 3.0d0*(ar(il,ik) - qq1a(il,ik))
                   al(il,ik) = ar(il,ik) - a6(il,ik)
                end if
             end if
          end do
       end do
       if (klmt <= 2) then
          do ik = k1p2, k2m2
             do il = I1, I2
                if (dca(il,ik) == 0.0d0) then
                   a6(il,ik) = 0.0d0
                   al(il,ik) = qq1a(il,ik)
                   ar(il,ik) = qq1a(il,ik)
                else
                   da1  = ar(il,ik) - al(il,ik)
                   da2  = da1*da1
                   a6da = a6(il,ik)*da1
                   if (a6da < -da2) then
                      a6(il,ik) = 3.0d0*(al(il,ik) - qq1a(il,ik))
                      ar(il,ik) = al(il,ik) - a6(il,ik)
                   else if (a6da > da2) then
                      a6(il,ik) = 3.0d0*(ar(il,ik) - qq1a(il,ik))
                      al(il,ik) = ar(il,ik) - a6(il,ik)
                   end if
                end if
             end do
          end do
       else
          ! TODO: klmt == 4 (Huynh) edge clip + recompute a6.
       end if

       ! forward flux: fz(ik+1) = wz(ik) * edge(interface ik/ik+1)
       fz(:,:) = 0.0d0
       do ik = K1, k2m1
          do il = I1, I2
             if (wza(il,ik) > 0.0d0) then
                cm = wza(il,ik)/dlp1a(il,ik)
                fz(il,ik+1) = wza(il,ik) * ( ar(il,ik) + 0.5d0*cm* &
                     (al(il,ik) - ar(il,ik) + a6(il,ik)*(1.0d0 - r23*cm)) )
             else
                cp = wza(il,ik)/dlp1a(il,ik+1)
                fz(il,ik+1) = wza(il,ik) * ( al(il,ik+1) + 0.5d0*cp* &
                     (al(il,ik+1) - ar(il,ik+1) - a6(il,ik+1)* &
                      (1.0d0 + r23*cp)) )
             end if
          end do
       end do

       ! forward divergence (tracer space): q_adv_bar = qq1 + div_z/delp1
       do ik = K1, K2
          do il = I1, I2
             q_adv_bar(il,ij,ik) = qq1a(il,ik) + &
                  (fz(il,ik) - fz(il,ik+1)) / dlp1a(il,ik)
          end do
       end do

    end do ijloop

  END SUBROUTINE Fzppm_Adj_RW

!------------------------------------------------------------------------------
  SUBROUTINE Lmtppm_Adj( lenx, lmt, a6, al, ar, dc, qa, a6_bar, al_bar, &
                         ar_bar, qa_bar )
!
! Transpose of Lmtppm (lmt=0 only; TODO lmt=1,2).  INPUTS a6/al/ar/dc/qa are
! the PRE-limiter (frozen) values; a6_bar/al_bar/ar_bar are the POST-limiter
! adjoints on entry and are returned as the PRE-limiter adjoints; qa_bar
! accumulates.
!
    INTEGER, INTENT(IN)    :: lenx, lmt
    REAL*8,  INTENT(IN)    :: a6(lenx), al(lenx), ar(lenx), dc(lenx), qa(lenx)
    REAL*8,  INTENT(INOUT) :: a6_bar(lenx), al_bar(lenx), ar_bar(lenx)
    REAL*8,  INTENT(INOUT) :: qa_bar(lenx)
    INTEGER :: il
    REAL*8  :: da1, da2, a6da, w6, wr, wl

    if (lmt == 0) then
       do il = 1, lenx
          if (dc(il) == 0.0d0) then
             ! forward: a6=0; al=qa; ar=qa  (all overwritten)
             qa_bar(il) = qa_bar(il) + al_bar(il) + ar_bar(il)
             al_bar(il) = 0.0d0
             ar_bar(il) = 0.0d0
             a6_bar(il) = 0.0d0
          else
             da1  = ar(il) - al(il)
             da2  = da1*da1
             a6da = a6(il)*da1
             w6 = a6_bar(il)
             wr = ar_bar(il)
             wl = al_bar(il)
             if (a6da < -da2) then
                ! reverse ar = al - a6
                wl = wl + wr
                w6 = w6 - wr
                ! reverse a6 = 3*(al - qa)
                wl = wl + 3.0d0*w6
                qa_bar(il) = qa_bar(il) - 3.0d0*w6
                al_bar(il) = wl
                ar_bar(il) = 0.0d0
                a6_bar(il) = 0.0d0
             else if (a6da > da2) then
                ! reverse al = ar - a6
                wr = wr + wl
                w6 = w6 - wl
                ! reverse a6 = 3*(ar - qa)
                wr = wr + 3.0d0*w6
                qa_bar(il) = qa_bar(il) - 3.0d0*w6
                ar_bar(il) = wr
                al_bar(il) = 0.0d0
                a6_bar(il) = 0.0d0
             end if
          end if
       end do
    else
       ! TODO: lmt = 1, 2
    end if
  END SUBROUTINE Lmtppm_Adj

!------------------------------------------------------------------------------
  SUBROUTINE Average_Const_Poles( dap ,   dbk,   rel_area, pctm1, const1, &
                                  JU1_GL, J2_GL, I2_GL,    I1,    I2,     &
                                  JU1,    J2,    ILO,    &
                                  IHI,    JULO,  JHI )
!
! Faithful copy of forward Average_Const_Poles (tpcore_fvdas_mod.f90 1170-1308).
! Mass-weighted mean of a tracer over each polar cap (2 latitude rows).
! Used in the adjoint driver to reproduce the forward polar averaging of the
! tracer BEFORE recomputing q_adv.
!
    INTEGER, INTENT(IN)   :: JU1_GL, J2_GL, I2_GL
    INTEGER, INTENT(IN)   :: I1, I2, JU1, J2, ILO, IHI, JULO, JHI
    REAL*8,  INTENT(IN)   :: dap, dbk
    REAL*8,  INTENT(IN)   :: rel_area(JU1:J2)
    REAL*8,  INTENT(IN)   :: pctm1( ILO:IHI, JULO:JHI )
    REAL*8,  INTENT(INOUT):: const1( I1:I2, JU1:J2)

    INTEGER :: ik, il
    REAL*8  :: meanq, sum1, sum2
    REAL*8  :: delp1n(i1:i2, j2-1:j2)
    REAL*8  :: delp1s(i1:i2,  ju1:ju1+1)

    if (ju1 == ju1_gl) then
       delp1s(i1:i2,ju1:ju1+1) = dap + (dbk * pctm1(i1:i2,ju1:ju1+1))
       sum1 = 0.0d0
       sum2 = 0.0d0
       do il = i1, i2
          sum1 = sum1 + Sum (const1  (il,ju1:ju1+1) *   &
               delp1s  (il,ju1:ju1+1) * rel_area(ju1:ju1+1)) &
               / (sum(rel_area) * i2_gl)
          sum2 = sum2 + Sum (delp1s  (il,ju1:ju1+1) * &
               rel_area(ju1:ju1+1)) / (sum(rel_area) * i2_gl)
       end do
       meanq = sum1 / sum2
       const1(:,ju1:ju1+1) = meanq
    end if

    if (j2 == j2_gl) then
       delp1n(i1:i2,j2-1:j2) = dap + (dbk * pctm1(i1:i2,j2-1:j2))
       sum1 = 0.0d0
       sum2 = 0.0d0
       do il = i1, i2
          sum1 = sum1 + Sum (const1  (il,j2-1:j2) * &
               delp1n  (il,j2-1:j2) * rel_area(j2-1:j2)) &
               / (sum(rel_area) * i2_gl)
          sum2 = sum2 + Sum (delp1n  (il,j2-1:j2) * &
               rel_area(j2-1:j2)) / (sum(rel_area) * i2_gl)
       end do
       meanq = sum1 / sum2
       const1(:,j2-1:j2) = meanq
    end if

  END SUBROUTINE Average_Const_Poles

!------------------------------------------------------------------------------
  SUBROUTINE Average_Const_Poles_Adj( dap, dbk, rel_area, pctm1, const1_bar, &
                                      JU1_GL, J2_GL, I2_GL, I1, I2, JU1, J2, &
                                      ILO, IHI, JULO, JHI )
!
! Transpose of Average_Const_Poles (in place).  The forward replaces the
! polar tracer by its mass-weighted mean; the adjoint scatters the polar
! adjoint back with the frozen weights.
!
    INTEGER, INTENT(IN) :: JU1_GL, J2_GL, I2_GL, I1, I2, JU1, J2
    INTEGER, INTENT(IN) :: ILO, IHI, JULO, JHI
    REAL*8,  INTENT(IN)    :: dap, dbk
    REAL*8,  INTENT(IN)    :: rel_area(JU1:J2)
    REAL*8,  INTENT(IN)    :: pctm1(ILO:IHI, JULO:JHI)
    REAL*8,  INTENT(INOUT) :: const1_bar(I1:I2, JU1:J2)
    INTEGER :: il, j
    REAL*8  :: meanq_bar, sum2
    REAL*8  :: delp1s(i1:i2, ju1:ju1+1)
    REAL*8  :: delp1n(i1:i2, j2-1:j2)

    if (ju1 == ju1_gl) then
       delp1s(i1:i2, ju1:ju1+1) = dap + dbk*pctm1(i1:i2, ju1:ju1+1)
       sum2 = 0.0d0
       do il = i1, i2
          do j = ju1, ju1+1
             sum2 = sum2 + delp1s(il,j)*rel_area(j)
          end do
       end do
       meanq_bar = 0.0d0
       do il = i1, i2
          do j = ju1, ju1+1
             meanq_bar = meanq_bar + const1_bar(il,j)
          end do
       end do
       do il = i1, i2
          do j = ju1, ju1+1
             const1_bar(il,j) = meanq_bar * delp1s(il,j)*rel_area(j) / sum2
          end do
       end do
    end if

    if (j2 == j2_gl) then
       delp1n(i1:i2, j2-1:j2) = dap + dbk*pctm1(i1:i2, j2-1:j2)
       sum2 = 0.0d0
       do il = i1, i2
          do j = j2-1, j2
             sum2 = sum2 + delp1n(il,j)*rel_area(j)
          end do
       end do
       meanq_bar = 0.0d0
       do il = i1, i2
          do j = j2-1, j2
             meanq_bar = meanq_bar + const1_bar(il,j)
          end do
       end do
       do il = i1, i2
          do j = j2-1, j2
             const1_bar(il,j) = meanq_bar * delp1n(il,j)*rel_area(j) / sum2
          end do
       end do
    end if
  END SUBROUTINE Average_Const_Poles_Adj

!------------------------------------------------------------------------------
!  Adjoint driver.
!------------------------------------------------------------------------------
  SUBROUTINE Tpcore_FvDas_Adj( dt, ae, IM, JM, KM, JFIRST, JLAST, ng, mg, nq, &
                               ak, bk, u, v, ps1, ps2, ps, q, iord, jord, &
                               kord, n_adj, XMASS, YMASS, MASSFLEW, MASSFLNS, &
                               MASSFLUP, AREA_M2, TCVV, ND24, ND25, ND26, &
                               FILL )
!
#   include "CMN_GCTM"
!
!  q     : the ADJOINT tracer field (INOUT).
!  The forward pre-Fzppm tracer q_adv is read internally from the Qadv_Tape
!  (tracers 44/45) and recomputed, to freeze the vertical PPM limiter.
!  Winds / mass fluxes are FORWARD (un-negated).  u and v are vestigial.
!
    REAL*8,  INTENT(IN)    :: dt, ae
    INTEGER, INTENT(IN)    :: IM, JM, KM, JFIRST, JLAST, ng, mg, nq
    INTEGER, INTENT(IN)    :: iord, jord, kord, n_adj
    REAL*8,  INTENT(IN)    :: ak(KM+1), bk(KM+1)
    REAL*8,  INTENT(IN)    :: u(:,:,:)
    REAL*8,  INTENT(INOUT) :: v(:,:,:)
    REAL*8,  INTENT(INOUT) :: ps1(IM, JFIRST:JLAST)
    REAL*8,  INTENT(INOUT) :: ps2(IM, JFIRST:JLAST)
    REAL*8,  INTENT(INOUT) :: q(:,:,:,:)
    REAL*8,  INTENT(IN)    :: XMASS(:,:,:), YMASS(:,:,:)
    REAL*8,  INTENT(IN)    :: AREA_M2(JM), TCVV(NQ)
    INTEGER, INTENT(IN)    :: ND24, ND25, ND26
    LOGICAL, INTENT(IN)    :: FILL
    REAL*8,  INTENT(INOUT) :: MASSFLEW(:,:,:,:)
    REAL*8,  INTENT(INOUT) :: MASSFLNS(:,:,:,:)
    REAL*8,  INTENT(INOUT) :: MASSFLUP(:,:,:,:)
    REAL*8,  INTENT(OUT)   :: ps(IM, JFIRST:JLAST)
!
!  LOCAL VARIABLES (frozen coefficients, recomputed identically to forward):
!
    INTEGER :: rj2m1, j1p, j2p, jn(km), js(km), il, ij, ik, iq
    REAL*8  :: dap(km), dbk(km)
    REAL*8  :: cx(im, jfirst-ng:jlast+ng, km)
    REAL*8  :: cy(im, jfirst:jlast+mg, km)
    REAL*8  :: delp1(im, jm, km), delp2(im, jm, km), delpm(im, jm, km)
    REAL*8  :: pu(im, jm, km), dpi(im, jm, km)
    REAL*8  :: geofac(jm), geofac_pc, dp, dps_ctm(im, jm)
    REAL*8  :: ua(im, jm, km), va(im, jm, km), wz(im, jm, km)
    REAL*8  :: dq1(im, jfirst-ng:jlast+ng, km)
    INTEGER, SAVE :: ilmt, jlmt, klmt
    LOGICAL, SAVE :: first_adj = .true.
!
!  ADJOINT WORK ARRAYS:
!
    REAL*8  :: dq1_bar(im, jm, km)
    REAL*8  :: q_adv_bar(im, jm, km)
    REAL*8  :: qqu_bar(im, jm), qqv_bar(im, jm)
    REAL*8  :: adx_bar(im, jm), ady_bar(im, jm)
    REAL*8  :: q_in_bar(im, jm)
!
!  FORWARD-RECOMPUTE WORK ARRAYS (recompute q_adv from the tape):
!
    REAL*8  :: q_adv(im, jm, km)
    REAL*8  :: qqu(im, jm), qqv(im, jm)
    REAL*8  :: adx(im, jm), ady(im, jm)
!
!  TAPE-READ FORWARD TRACER (CO2=44, CO2ff=45), one record per sub-step:
!
    REAL*8  :: q_fwd44(im, jm, km)
    REAL*8  :: q_fwd45(im, jm, km)

    !--------------------------------------------------------------------
    !  Recompute frozen coefficients (SAME as forward, but SKIP the
    !  Average_Const_Poles call which modifies the tracer, not a frozen
    !  coefficient).
    !--------------------------------------------------------------------
    va = 0.0d0
    j1p = 3
    j2p = jm - j1p + 1

    call Average_Press_Poles( area_m2, ps1, 1, im, 1, jm, 1, im, 1, jm )
    call Average_Press_Poles( area_m2, ps2, 1, im, 1, jm, 1, im, 1, jm )

    rj2m1 = jm - 1
    dp    = PI / rj2m1
    do ij = 1, jm
       geofac(ij) = dp / (2.0d0 * area_m2(ij)/(sum(area_m2) * im) * im)
    end do
    geofac_pc = dp / (2.0d0 * (sum(area_m2(1:2))/(sum(area_m2) * im)) * im)

    if (first_adj) then
       first_adj = .false.
       call Set_Lmts( ilmt, jlmt, klmt, im, jm, iord, jord, kord )
    end if

    do ik = 1, km
       dap(ik) = ak(ik+1) - ak(ik)
       dbk(ik) = bk(ik+1) - bk(ik)
    end do

    do ik = 1, km
       call Set_Press_Terms( dap(ik), dbk(ik), ps1, ps2, delp1(:,:,ik), &
            delpm(:,:,ik), pu(:,:,ik), 1, jm, 1, im, 1, jm, j1p, j2p, &
            1, im, 1, jm )
       call Calc_Courant( cose, delpm(:,:,ik), pu(:,:,ik), xmass(:,:,ik), &
            ymass(:,:,ik), cx(:,:,ik), cy(:,:,ik), j1p, j2p, 1, jm, 1, im, &
            1, jm, 1, im, 1, jm )
       call Calc_Divergence( .true., geofac_pc, geofac, dpi(:,:,ik), &
            xmass(:,:,ik), ymass(:,:,ik), j1p, j2p, 1, im, 1, jm, 1, im, &
            1, jm, 1, im, 1, jm )
       call Set_Cross_Terms( cx(:,:,ik), cy(:,:,ik), ua(:,:,ik), va(:,:,ik), &
            j1p, j2p, 1, im, 1, jm, 1, im, 1, jm, 1, im, 1, jm, .true. )
    end do

    dps_ctm(:,:) = sum(dpi, dim=3)
    call Calc_Vert_Mass_Flux( dbk, dps_ctm, dpi, wz, 1, im, 1, jm, 1, km )
    call Set_Jn_Js( jn, js, cx, 1, im, 1, jm, 1, jm, j1p, j2p, 1, im, 1, jm, &
         1, km )

    do ik = 1, km
       do ij = 1, jm
          do il = 1, im
             delp2(il,ij,ik) = dap(ik) + dbk(ik)*ps2(il,ij)
          end do
       end do
    end do
    ps = ak(1) + sum(delp2, dim=3)

    !--------------------------------------------------------------------
    !  Read the forward tape ONCE for this sub-step: one record holds the
    !  forward pre-transport tracer for CO2 (44) and CO2ff (45).
    !--------------------------------------------------------------------
    q_fwd44(:,:,:) = 0.0d0
    q_fwd45(:,:,:) = 0.0d0
    call Qadv_Tape_Read( q_fwd44, q_fwd45 )

    !--------------------------------------------------------------------
    !  Reverse transport, per tracer.
    !--------------------------------------------------------------------
    do iq = 1, nq

       ! reverse the trailing pole copy: forward did
       !   q(:,2,:,iq)=q(:,1,:,iq); q(:,jm-1,:,iq)=q(:,jm,:,iq)
       if (j1p /= 2) then
          do ik = 1, km
             do il = 1, im
                q(il,1,ik,iq)    = q(il,1,ik,iq)    + q(il,2,ik,iq)
                q(il,jm,ik,iq)   = q(il,jm,ik,iq)   + q(il,jm-1,ik,iq)
                q(il,2,ik,iq)    = 0.0d0
                q(il,jm-1,ik,iq) = 0.0d0
             end do
          end do
       end if

       ! [J]^T: dq1_bar = q_bar / delp2
       do ik = 1, km
          do ij = 1, jm
             do il = 1, im
                dq1_bar(il,ij,ik) = q(il,ij,ik,iq) / delp2(il,ij,ik)
             end do
          end do
       end do

       ! [H]^T: q_adv_bar = Fzppm_Adj_PPM(dq1_bar, q_adv)  (full 3-D, once).
       ! Only tracers 44/45 are taped; for the others the adjoint seed q_bar
       ! is zero in the C-branch test, so q_adv_bar stays zero and the
       ! vertical adjoint is skipped.
       if ( iq == 44 .or. iq == 45 ) then

          ! Recompute q_adv = q_fwd + ady + adx (forward [B]-[E]) from the
          ! tape-read forward tracer, reproducing the forward polar
          ! averaging of the tracer first.
          if ( iq == 44 ) then
             q_adv(:,:,:) = q_fwd44(:,:,:)
          else
             q_adv(:,:,:) = q_fwd45(:,:,:)
          end if
          if (j1p /= 2) then
             do ik = 1, km
                call Average_Const_Poles( dap(ik), dbk(ik), area_m2, ps1, &
                     q_adv(:,:,ik), 1, jm, im, 1, im, 1, jm, 1, im, 1, jm )
             end do
          end if
          do ik = 1, km
             call Calc_Advec_Cross_Terms( jn(ik), js(ik), q_adv(:,:,ik), &
                  qqu, qqv, ua(:,:,ik), va(:,:,ik), j1p, j2p, im, 1, jm, &
                  1, im, 1, jm, 1, im, 1, jm, .true. )
             call Xadv_Dao2( 2, jn(ik), js(ik), adx, qqv, ua(:,:,ik), &
                  1, im, 1, jm, 1, jm, j1p, j2p, 1, im, 1, jm )
             call Yadv_Dao2( 2, ady, qqu, va(:,:,ik), 1, im, 1, jm, j1p, j2p, &
                  1, im, 1, jm, 1, im, 1, jm )
             do ij = 1, jm
                do il = 1, im
                   q_adv(il,ij,ik) = q_adv(il,ij,ik) + ady(il,ij) + adx(il,ij)
                end do
             end do
          end do

          call Fzppm_Adj_PPM( klmt, delp1, wz, q_adv, dq1_bar, q_adv_bar, &
               j1p, 1, jm, 1, im, 1, jm, im, km, 1, im, 1, jm, 1, km )
       else
          ! non-CO2 (reactive) tracers: no forward tracer tape, so apply the
          ! FORWARD PPM vertical transport (reverse-wind behaviour) to the
          ! adjoint field.  This is diffusive and damps the KPP chemical-adjoint
          ! instability, trading exactness for stability.
          call Fzppm_Adj_RW( klmt, delp1, wz, dq1_bar, q_adv_bar, j1p, 1, jm, &
               1, im, 1, jm, 1, im, 1, jm, 1, km )
       end if

       ! reverse horizontal operators, per level (reverse order)
       do ik = km, 1, -1

          qqu_bar(:,:) = 0.0d0
          qqv_bar(:,:) = 0.0d0

          ! [G]^T: Ytp_Adj (produces qqu_bar; modifies dq1_bar pole rows)
          call Ytp_Adj( jlmt, geofac_pc, geofac, cy(:,:,ik), dq1_bar(:,:,ik), &
               qqu_bar, ymass(:,:,ik), j1p, j2p, 1, im, 1, jm, im, 1, im, &
               1, jm, 1, im, 1, jm, jord )

          ! [F]^T: Xtp_Adj (produces qqv_bar; reads dq1_bar)
          call Xtp_Adj( ilmt, jn(ik), js(ik), pu(:,:,ik), cx(:,:,ik), &
               dq1_bar(:,:,ik), qqv_bar, xmass(:,:,ik), j1p, j2p, im, 1, jm, &
               1, im, 1, jm, 1, im, 1, jm, IORD )

          ! [E]^T: q_adv = q_old + ady + adx  =>
          !   q_old_bar += q_adv_bar; ady_bar += q_adv_bar; adx_bar += q_adv_bar
          do ij = 1, jm
             do il = 1, im
                q_in_bar(il,ij) = q_adv_bar(il,ij,ik)
                ady_bar(il,ij)  = q_adv_bar(il,ij,ik)
                adx_bar(il,ij)  = q_adv_bar(il,ij,ik)
             end do
          end do

          ! [D]^T: qqu_bar += Yadv_Dao2_Adj(ady_bar)
          call Yadv_Dao2_Adj( 2, ady_bar, qqu_bar, va(:,:,ik), 1, im, 1, jm, &
               j1p, j2p, 1, im, 1, jm, 1, im, 1, jm )

          ! [C]^T: qqv_bar += Xadv_Dao2_Adj(adx_bar)
          call Xadv_Dao2_Adj( 2, jn(ik), js(ik), adx_bar, qqv_bar, ua(:,:,ik), &
               1, im, 1, jm, 1, jm, j1p, j2p, 1, im, 1, jm )

          ! [B]^T: q_in_bar += Calc_Advec_Cross_Terms_Adj(qqu_bar, qqv_bar)
          call Calc_Advec_Cross_Terms_Adj( jn(ik), js(ik), q_in_bar, qqu_bar, &
               qqv_bar, ua(:,:,ik), va(:,:,ik), j1p, j2p, im, 1, jm, 1, im, &
               1, jm, 1, im, 1, jm )

          ! [A]^T: q_in_bar += dq1_bar * delp1
          do ij = 1, jm
             do il = 1, im
                q_in_bar(il,ij) = q_in_bar(il,ij) + &
                                  dq1_bar(il,ij,ik) * delp1(il,ij,ik)
             end do
          end do

          q(:,:,ik,iq) = q_in_bar(:,:)
       end do

       ! reverse the forward Average_Const_Poles (polar tracer averaging)
       do ik = 1, km
          call Average_Const_Poles_Adj( dap(ik), dbk(ik), area_m2, ps1, &
               q(:,:,ik,iq), 1, jm, im, 1, im, 1, jm, 1, im, 1, jm )
       end do

    end do

  END SUBROUTINE Tpcore_FvDas_Adj

END MODULE Tpcore_FvDas_Adj_Mod
