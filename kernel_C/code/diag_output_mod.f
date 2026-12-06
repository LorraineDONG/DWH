      MODULE DIAG_OUTPUT_MOD
!
!***********************************************************************
!  Module DIAG_OUTPUT_MOD (dkh, 2026-11, WP6 of Codex plan)
!
!  Per-iteration NetCDF diagnostics for the joint 4D-Var in 13-param
!  field mode.  Output directory ./diag_nc/ (created on first call).
!
!  Files:
!    state.nc            state(iter,p,lon,lat)   log control vector
!    gradient.nc         gradient(iter,p,lon,lat) log-space grad
!    emission.nc         emission(iter,sp,sec,lon,lat) sector factors
!    cost_grid.nc        cost_grid(iter,cat,lon,lat)
!    c_flux_gradient.nc  g_f_phys, g_f_log (iter,lon,lat)
!    p_obs_no2.nc / p_obs_so2.nc / p_obs_co.nc / c_obs_XCO2EN.nc
!    adjoint_seed.nc     obs-level records
!    iteration_metrics.csv / evaluations.csv (text)
!***********************************************************************
!
      USE NETCDF
      USE ADJ_ARRAYS_MOD, ONLY : NNEMS, EMS_SF, EMS_SF_ADJ
      USE SECTOR_EMIS_MOD, ONLY : GET_SECTOR_EMISSION

      IMPLICIT NONE

#     include "CMN_SIZE"

      PRIVATE

      PUBLIC :: DIAG_OUTPUT_INIT
      PUBLIC :: DIAG_OUTPUT_ADD_OBS
      PUBLIC :: DIAG_OUTPUT_CAPTURE_GRADIENT
      PUBLIC :: DIAG_OUTPUT_ADD_GF
      PUBLIC :: DIAG_OUTPUT_ADD_COST
      PUBLIC :: DIAG_OUTPUT_WRITE_ITER

      !-----------------------------------------------------------------
      ! Buffers
      !-----------------------------------------------------------------
      LOGICAL, SAVE             :: INIT_DONE = .FALSE.
      INTEGER, PARAMETER        :: NOBSMAX = 700000

      ! obs fields: 1 t, 2 lon, 3 lat, 4 obs, 5 sim, 6 diff, 7 err,
      !             8 wres, 9 seed, 10 air, 11 ff
      REAL*8, ALLOCATABLE, SAVE :: OBUF(:,:,:)
      INTEGER, SAVE             :: OCNT(4)

      REAL*8, ALLOCATABLE, SAVE :: GRADBUF(:,:,:)
      REAL*8, ALLOCATABLE, SAVE :: GFBUF(:,:)
      REAL*8, ALLOCATABLE, SAVE :: GFLBUF(:,:)
      REAL*8, ALLOCATABLE, SAVE :: CBUF(:,:,:)

      ! file/dim/var ids for state.nc, gradient.nc
      INTEGER, SAVE :: ST_NC, ST_ITER, ST_P, ST_LON, ST_LAT, ST_VAR
      INTEGER, SAVE :: GR_NC, GR_ITER, GR_P, GR_LON, GR_LAT, GR_VAR
      ! emission.nc
      INTEGER, SAVE :: EM_NC, EM_ITER, EM_SP, EM_SE, EM_LO, EM_LA
      INTEGER, SAVE :: EM_VAR
      ! cost_grid.nc
      INTEGER, SAVE :: CG_NC, CG_ITER, CG_CAT, CG_LO, CG_LA, CG_VAR
      ! c_flux_gradient.nc
      INTEGER, SAVE :: GF_NC, GF_ITER, GF_LO, GF_LA, GF_PH, GF_LG
      ! p_obs_no2
      INTEGER, SAVE :: PN_NC, PN_OBS, PN_T, PN_LO, PN_LA
      INTEGER, SAVE :: PN_OB, PN_SI, PN_DI, PN_ER, PN_WR, PN_SD
      ! p_obs_so2
      INTEGER, SAVE :: PS_NC, PS_OBS, PS_T, PS_LO, PS_LA
      INTEGER, SAVE :: PS_OB, PS_SI, PS_DI, PS_ER, PS_WR, PS_SD
      ! p_obs_co
      INTEGER, SAVE :: PC_NC, PC_OBS, PC_T, PC_LO, PC_LA
      INTEGER, SAVE :: PC_OB, PC_SI, PC_DI, PC_ER, PC_WR, PC_SD
      ! c_obs_XCO2EN
      INTEGER, SAVE :: CX_NC, CX_OBS, CX_T, CX_LO, CX_LA
      INTEGER, SAVE :: CX_OB, CX_SI, CX_DI, CX_ER, CX_WR, CX_SD
      INTEGER, SAVE :: CX_AI, CX_FF
      ! adjoint_seed.nc
      INTEGER, SAVE :: SD_NC, SD_OBS, SD_T, SD_LO, SD_LA, SD_VAR

      CONTAINS

      SUBROUTINE CHK( STATUS, MSG )
!
!***********************************************************************
!  NetCDF error check. (dkh, 2026-11)
!***********************************************************************
!
      INTEGER,          INTENT(IN) :: STATUS
      CHARACTER(LEN=*), INTENT(IN) :: MSG
      IF ( STATUS /= NF90_NOERR ) THEN
         PRINT*, 'DIAG_OUTPUT ERROR: ', MSG
         PRINT*, '  netCDF status = ', STATUS
         STOP 'DIAG_OUTPUT_MOD: netCDF failure'
      ENDIF
      END SUBROUTINE CHK

      SUBROUTINE DIAG_OUTPUT_INIT
!
!***********************************************************************
!  Creates ./diag_nc/ files once. (dkh, 2026-11)
!***********************************************************************
!
      INTEGER :: IOS, DAI, DFF
      LOGICAL :: EXISTS

      IF ( INIT_DONE ) RETURN

!$OMP CRITICAL ( DIAG_INIT )
      IF ( INIT_DONE ) GOTO 999

      CALL SYSTEM( 'mkdir -p diag_nc' )

      ALLOCATE( OBUF( NOBSMAX, 11, 4 ), STAT=IOS )
      IF ( IOS /= 0 ) STOP 'DIAG_OUTPUT_MOD: OBUF alloc'
      ALLOCATE( GRADBUF( NNEMS, IIPAR, JJPAR ), STAT=IOS )
      IF ( IOS /= 0 ) STOP 'DIAG_OUTPUT_MOD: GRADBUF alloc'
      ALLOCATE( GFBUF( IIPAR, JJPAR ), GFLBUF( IIPAR, JJPAR ),
     &          CBUF( 5, IIPAR, JJPAR ), STAT=IOS )
      IF ( IOS /= 0 ) STOP 'DIAG_OUTPUT_MOD: GF/CBUF alloc'
      OBUF    = 0d0
      OCNT    = 0
      GRADBUF = 0d0
      GFBUF   = 0d0
      GFLBUF  = 0d0
      CBUF    = 0d0

      ! G6 append fix: re-open existing iter files + inquire IDs (dkh 2026-11-17)
      INQUIRE( FILE='diag_nc/state.nc', EXIST=EXISTS )
      IF ( EXISTS ) THEN
         CALL CHK( NF90_OPEN('diag_nc/state.nc', NF90_WRITE, ST_NC),
     &        'open state (append)' )
         CALL CHK( NF90_INQ_DIMID(ST_NC,'iter',ST_ITER),
     &        'inq it state' )
         CALL CHK( NF90_INQ_VARID(ST_NC,'state',ST_VAR),
     &        'inq var state' )
         CALL CHK( NF90_CLOSE( ST_NC ), 'close state' )
         CALL CHK( NF90_OPEN('diag_nc/gradient.nc', NF90_WRITE, GR_NC),
     &        'open grad (append)' )
         CALL CHK( NF90_INQ_DIMID(GR_NC,'iter',GR_ITER),
     &        'inq it grad' )
         CALL CHK( NF90_INQ_VARID(GR_NC,'gradient',GR_VAR),
     &        'inq var grad' )
         CALL CHK( NF90_CLOSE( GR_NC ), 'close grad' )
         CALL CHK( NF90_OPEN('diag_nc/emission.nc', NF90_WRITE, EM_NC),
     &        'open emis (append)' )
         CALL CHK( NF90_INQ_DIMID(EM_NC,'iter',EM_ITER),
     &        'inq it emis' )
         CALL CHK( NF90_INQ_VARID(EM_NC,'emission',EM_VAR),
     &        'inq var emis' )
         CALL CHK( NF90_CLOSE( EM_NC ), 'close emis' )
         CALL CHK( NF90_OPEN('diag_nc/cost_grid.nc', NF90_WRITE, CG_NC),
     &        'open cost (append)' )
         CALL CHK( NF90_INQ_DIMID(CG_NC,'iter',CG_ITER),
     &        'inq it cost' )
         CALL CHK( NF90_INQ_VARID(CG_NC,'cost_grid',CG_VAR),
     &        'inq var cost' )
         CALL CHK( NF90_CLOSE( CG_NC ), 'close cost' )
         CALL CHK( NF90_OPEN('diag_nc/c_flux_gradient.nc', NF90_WRITE,
     &        GF_NC), 'open gflux (append)' )
         CALL CHK( NF90_INQ_DIMID(GF_NC,'iter',GF_ITER),
     &        'inq it gflux' )
         CALL CHK( NF90_INQ_VARID(GF_NC,'g_f_phys',GF_PH),
     &        'inq var g_f_phys' )
         CALL CHK( NF90_INQ_VARID(GF_NC,'g_f_log',GF_LG),
     &        'inq var g_f_log' )
         CALL CHK( NF90_CLOSE( GF_NC ), 'close gflux' )
         GOTO 100
      END IF

      !------------------------------- state.nc (iter,p,lon,lat)
      CALL CHK( NF90_CREATE( 'diag_nc/state.nc',
     &     IOR(NF90_CLOBBER,NF90_NETCDF4), ST_NC ),
     &     'create state.nc' )
      CALL CHK( NF90_DEF_DIM( ST_NC, 'iter', NF90_UNLIMITED,
     &          ST_ITER ), 'def iter state' )
      CALL CHK( NF90_DEF_DIM( ST_NC, 'p', NNEMS, ST_P ),
     &          'def p state' )
      CALL CHK( NF90_DEF_DIM( ST_NC, 'lon', IIPAR, ST_LON ),
     &          'def lon state' )
      CALL CHK( NF90_DEF_DIM( ST_NC, 'lat', JJPAR, ST_LAT ),
     &          'def lat state' )
      CALL CHK( NF90_DEF_VAR( ST_NC, 'state', NF90_DOUBLE,
     &          (/ ST_ITER, ST_P, ST_LON, ST_LAT /), ST_VAR ),
     &          'def var state' )
      CALL CHK( NF90_PUT_ATT( ST_NC, ST_VAR, 'long_name',
     &          'log control vector, 13 params per gridbox' ),
     &          'att state' )
      CALL CHK( NF90_ENDDEF( ST_NC ), 'enddef state' )
      CALL CHK( NF90_CLOSE( ST_NC ), 'close state' )

      !------------------------------- gradient.nc
      CALL CHK( NF90_CREATE( 'diag_nc/gradient.nc',
     &     IOR(NF90_CLOBBER,NF90_NETCDF4), GR_NC ),
     &     'create gradient.nc' )
      CALL CHK( NF90_DEF_DIM( GR_NC, 'iter', NF90_UNLIMITED,
     &          GR_ITER ), 'def iter grad' )
      CALL CHK( NF90_DEF_DIM( GR_NC, 'p', NNEMS, GR_P ),
     &          'def p grad' )
      CALL CHK( NF90_DEF_DIM( GR_NC, 'lon', IIPAR, GR_LON ),
     &          'def lon grad' )
      CALL CHK( NF90_DEF_DIM( GR_NC, 'lat', JJPAR, GR_LAT ),
     &          'def lat grad' )
      CALL CHK( NF90_DEF_VAR( GR_NC, 'gradient', NF90_DOUBLE,
     &          (/ GR_ITER, GR_P, GR_LON, GR_LAT /), GR_VAR ),
     &          'def var grad' )
      CALL CHK( NF90_PUT_ATT( GR_NC, GR_VAR, 'long_name',
     &          'log-space adjoint gradient dJ/dln' ),
     &          'att grad' )
      CALL CHK( NF90_ENDDEF( GR_NC ), 'enddef grad' )
      CALL CHK( NF90_CLOSE( GR_NC ), 'close grad' )

      !------------------------------- emission.nc
      CALL CHK( NF90_CREATE( 'diag_nc/emission.nc',
     &     IOR(NF90_CLOBBER,NF90_NETCDF4), EM_NC ),
     &     'create emission.nc' )
      CALL CHK( NF90_DEF_DIM( EM_NC, 'iter', NF90_UNLIMITED,
     &          EM_ITER ), 'def iter emis' )
      CALL CHK( NF90_DEF_DIM( EM_NC, 'sp', 4, EM_SP ),
     &          'def sp emis' )
      CALL CHK( NF90_DEF_DIM( EM_NC, 'sec', 4, EM_SE ),
     &          'def sec emis' )
      CALL CHK( NF90_DEF_DIM( EM_NC, 'lon', IIPAR, EM_LO ),
     &          'def lon emis' )
      CALL CHK( NF90_DEF_DIM( EM_NC, 'lat', JJPAR, EM_LA ),
     &          'def lat emis' )
      CALL CHK( NF90_DEF_VAR( EM_NC, 'emission', NF90_DOUBLE,
     &          (/ EM_ITER, EM_SP, EM_SE, EM_LO, EM_LA /), EM_VAR ),
     &          'def var emis' )
      CALL CHK( NF90_PUT_ATT( EM_NC, EM_VAR, 'long_name',
     &          'sector factor f*exp(u)*exp(v); sp=NOx/SO2/CO/CO2' ),
     &          'att emis' )
      CALL CHK( NF90_ENDDEF( EM_NC ), 'enddef emis' )
      CALL CHK( NF90_CLOSE( EM_NC ), 'close emis' )

      !------------------------------- cost_grid.nc (iter,cat,lon,lat)
      CALL CHK( NF90_CREATE( 'diag_nc/cost_grid.nc',
     &     IOR(NF90_CLOBBER,NF90_NETCDF4), CG_NC ),
     &     'create cost_grid.nc' )
      CALL CHK( NF90_DEF_DIM( CG_NC, 'iter', NF90_UNLIMITED,
     &          CG_ITER ), 'def iter cost' )
      CALL CHK( NF90_DEF_DIM( CG_NC, 'cat', 5, CG_CAT ),
     &          'def cat cost' )
      CALL CHK( NF90_DEF_DIM( CG_NC, 'lon', IIPAR, CG_LO ),
     &          'def lon cost' )
      CALL CHK( NF90_DEF_DIM( CG_NC, 'lat', JJPAR, CG_LA ),
     &          'def lat cost' )
      CALL CHK( NF90_DEF_VAR( CG_NC, 'cost_grid', NF90_DOUBLE,
     &          (/ CG_ITER, CG_CAT, CG_LO, CG_LA /), CG_VAR ),
     &          'def var cost' )
      CALL CHK( NF90_PUT_ATT( CG_NC, CG_VAR, 'long_name',
     &          '1=NO2 2=SO2 3=CO 4=XCO2EN 5=prior' ),
     &          'att cost' )
      CALL CHK( NF90_ENDDEF( CG_NC ), 'enddef cost' )
      CALL CHK( NF90_CLOSE( CG_NC ), 'close cost' )

      !------------------------------- c_flux_gradient.nc
      CALL CHK( NF90_CREATE( 'diag_nc/c_flux_gradient.nc',
     &     IOR(NF90_CLOBBER,NF90_NETCDF4), GF_NC ),
     &     'create c_flux_gradient.nc' )
      CALL CHK( NF90_DEF_DIM( GF_NC, 'iter', NF90_UNLIMITED,
     &          GF_ITER ), 'def iter gflux' )
      CALL CHK( NF90_DEF_DIM( GF_NC, 'lon', IIPAR, GF_LO ),
     &          'def lon gflux' )
      CALL CHK( NF90_DEF_DIM( GF_NC, 'lat', JJPAR, GF_LA ),
     &          'def lat gflux' )
      CALL CHK( NF90_DEF_VAR( GF_NC, 'g_f_phys', NF90_DOUBLE,
     &          (/ GF_ITER, GF_LO, GF_LA /), GF_PH ),
     &          'def var g_f_phys' )
      CALL CHK( NF90_PUT_ATT( GF_NC, GF_PH, 'long_name',
     &          'dJ_C/dF_CO2 physical space' ), 'att g_f_phys' )
      CALL CHK( NF90_DEF_VAR( GF_NC, 'g_f_log', NF90_DOUBLE,
     &          (/ GF_ITER, GF_LO, GF_LA /), GF_LG ),
     &          'def var g_f_log' )
      CALL CHK( NF90_PUT_ATT( GF_NC, GF_LG, 'long_name',
     &          'dJ_C/dlnF_CO2 log space' ), 'att g_f_log' )
      CALL CHK( NF90_ENDDEF( GF_NC ), 'enddef gflux' )
      CALL CHK( NF90_CLOSE( GF_NC ), 'close gflux' )

100   CONTINUE

      !------------------------------- p_obs_no2.nc
      CALL MAKE_OBS_FILE( 'diag_nc/p_obs_no2.nc', PN_NC, PN_OBS,
     &     PN_T, PN_LO, PN_LA, PN_OB, PN_SI, PN_DI, PN_ER, PN_WR,
     &     PN_SD, DAI, DFF, .FALSE. )
      !------------------------------- p_obs_so2.nc
      CALL MAKE_OBS_FILE( 'diag_nc/p_obs_so2.nc', PS_NC, PS_OBS,
     &     PS_T, PS_LO, PS_LA, PS_OB, PS_SI, PS_DI, PS_ER, PS_WR,
     &     PS_SD, DAI, DFF, .FALSE. )
      !------------------------------- p_obs_co.nc
      CALL MAKE_OBS_FILE( 'diag_nc/p_obs_co.nc', PC_NC, PC_OBS,
     &     PC_T, PC_LO, PC_LA, PC_OB, PC_SI, PC_DI, PC_ER, PC_WR,
     &     PC_SD, DAI, DFF, .FALSE. )
      !------------------------------- c_obs_XCO2EN.nc
      CALL MAKE_OBS_FILE( 'diag_nc/c_obs_XCO2EN.nc', CX_NC, CX_OBS,
     &     CX_T, CX_LO, CX_LA, CX_OB, CX_SI, CX_DI, CX_ER, CX_WR,
     &     CX_SD, CX_AI, CX_FF, .TRUE. )
      !------------------------------- adjoint_seed.nc
      CALL CHK( NF90_CREATE( 'diag_nc/adjoint_seed.nc',
     &     IOR(NF90_CLOBBER,NF90_NETCDF4), SD_NC ),
     &     'create adjoint_seed.nc' )
      CALL CHK( NF90_DEF_DIM( SD_NC, 'obs', NF90_UNLIMITED,
     &          SD_OBS ), 'def obs seed' )
      CALL CHK( NF90_DEF_VAR( SD_NC, 'time', NF90_DOUBLE,
     &          (/ SD_OBS /), SD_T ), 'def var seed time' )
      CALL CHK( NF90_DEF_VAR( SD_NC, 'lon', NF90_DOUBLE,
     &          (/ SD_OBS /), SD_LO ), 'def var seed lon' )
      CALL CHK( NF90_DEF_VAR( SD_NC, 'lat', NF90_DOUBLE,
     &          (/ SD_OBS /), SD_LA ), 'def var seed lat' )
      CALL CHK( NF90_DEF_VAR( SD_NC, 'seed', NF90_DOUBLE,
     &          (/ SD_OBS /), SD_VAR ), 'def var seed' )
      CALL CHK( NF90_ENDDEF( SD_NC ), 'enddef seed' )
      CALL CHK( NF90_CLOSE( SD_NC ), 'close seed' )

      !------------------------------- csv headers
      IF ( .NOT. EXISTS ) THEN
      OPEN( 777, FILE='diag_nc/iteration_metrics.csv',
     &      STATUS='REPLACE', ACTION='WRITE' )
      WRITE( 777, '(A)' ) 'N_CALC,COST_FUNC,COST_NO2,COST_SO2,' //
     &     'COST_CO,COST_XCO2EN,COST_PRIOR,NOPT,GNORM2,GNORMI'
      CLOSE( 777 )
      OPEN( 778, FILE='diag_nc/evaluations.csv', STATUS='REPLACE',
     &      ACTION='WRITE' )
      WRITE( 778, '(A)' ) 'RUN_ID,COST_FUNC,COST_NO2,COST_SO2,' //
     &     'COST_CO,COST_XCO2EN,COST_PRIOR'
      CLOSE( 778 )
      END IF

      INIT_DONE = .TRUE.
      PRINT*, 'DIAG_OUTPUT_INIT: diag_nc/ files created'
999   CONTINUE
!$OMP END CRITICAL ( DIAG_INIT )

      END SUBROUTINE DIAG_OUTPUT_INIT

      SUBROUTINE MAKE_OBS_FILE( PATH, NC, OB, T, LO, LA, OV, SV, DV,
     &                          EV, WV, SD, AI, FF, HAS_AIR )
!
!***********************************************************************
!  Creates one obs-level NetCDF file. (dkh, 2026-11)
!***********************************************************************
!
      CHARACTER(LEN=*), INTENT(IN) :: PATH
      INTEGER, INTENT(OUT) :: NC, OB, T, LO, LA, OV, SV, DV, EV
      INTEGER, INTENT(OUT) :: WV, SD, AI, FF
      LOGICAL, INTENT(IN)  :: HAS_AIR

      CALL CHK( NF90_CREATE( TRIM(PATH),
     &     IOR(NF90_CLOBBER,NF90_NETCDF4), NC ),
     &     'create obs file' )
      CALL CHK( NF90_DEF_DIM( NC, 'obs', NF90_UNLIMITED, OB ),
     &          'def obs dim' )
      CALL CHK( NF90_DEF_VAR( NC, 'time', NF90_DOUBLE,
     &          (/ OB /), T ), 'def obs time' )
      CALL CHK( NF90_DEF_VAR( NC, 'lon', NF90_DOUBLE,
     &          (/ OB /), LO ), 'def obs lon' )
      CALL CHK( NF90_DEF_VAR( NC, 'lat', NF90_DOUBLE,
     &          (/ OB /), LA ), 'def obs lat' )
      CALL CHK( NF90_DEF_VAR( NC, 'obs', NF90_DOUBLE,
     &          (/ OB /), OV ), 'def obs val' )
      CALL CHK( NF90_DEF_VAR( NC, 'sim', NF90_DOUBLE,
     &          (/ OB /), SV ), 'def obs sim' )
      CALL CHK( NF90_DEF_VAR( NC, 'diff', NF90_DOUBLE,
     &          (/ OB /), DV ), 'def obs diff' )
      CALL CHK( NF90_DEF_VAR( NC, 'err', NF90_DOUBLE,
     &          (/ OB /), EV ), 'def obs err' )
      CALL CHK( NF90_DEF_VAR( NC, 'wres', NF90_DOUBLE,
     &          (/ OB /), WV ), 'def obs wres' )
      CALL CHK( NF90_DEF_VAR( NC, 'seed', NF90_DOUBLE,
     &          (/ OB /), SD ), 'def obs seed' )
      IF ( HAS_AIR ) THEN
         CALL CHK( NF90_DEF_VAR( NC, 'air_mass', NF90_DOUBLE,
     &             (/ OB /), AI ), 'def obs air' )
         CALL CHK( NF90_DEF_VAR( NC, 'ff_mass', NF90_DOUBLE,
     &             (/ OB /), FF ), 'def obs ff' )
      ENDIF
      CALL CHK( NF90_ENDDEF( NC ), 'enddef obs' )
      CALL CHK( NF90_CLOSE( NC ), 'close obs' )

      END SUBROUTINE MAKE_OBS_FILE

      SUBROUTINE DIAG_OUTPUT_ADD_OBS( IT, T, LON, LAT, OBS, SIM, ERR,
     &                                FORCE, SEED, AIR, FF )
!
!***********************************************************************
!  Buffer one obs record. IT: 1=NO2 2=SO2 3=CO 4=XCO2EN.
!  (dkh, 2026-11)
!***********************************************************************
!
      INTEGER, INTENT(IN) :: IT
      REAL*8,  INTENT(IN) :: T, LON, LAT, OBS, SIM, ERR, FORCE
      REAL*8,  INTENT(IN) :: SEED, AIR, FF
      INTEGER             :: N

      IF ( .not. INIT_DONE ) CALL DIAG_OUTPUT_INIT
      IF ( IT < 1 .OR. IT > 4 ) RETURN
      IF ( OCNT(IT) >= NOBSMAX ) THEN
         IF ( OCNT(IT) == NOBSMAX ) PRINT*,
     &      'DIAG_OUTPUT_ADD_OBS: buffer full type', IT
         OCNT(IT) = OCNT(IT) + 1
         RETURN
      ENDIF
!$OMP CRITICAL ( DIAG_OBSBUF )
      N = OCNT(IT) + 1
      OCNT(IT) = N
      OBUF(N,1,IT)  = T
      OBUF(N,2,IT)  = LON
      OBUF(N,3,IT)  = LAT
      OBUF(N,4,IT)  = OBS
      OBUF(N,5,IT)  = SIM
      OBUF(N,6,IT)  = SIM - OBS
      OBUF(N,7,IT)  = ERR
      OBUF(N,8,IT)  = FORCE
      OBUF(N,9,IT)  = SEED
      OBUF(N,10,IT) = AIR
      OBUF(N,11,IT) = FF
!$OMP END CRITICAL ( DIAG_OBSBUF )

      END SUBROUTINE DIAG_OUTPUT_ADD_OBS

      SUBROUTINE DIAG_OUTPUT_CAPTURE_GRADIENT
!
!***********************************************************************
!  Copy log-space EMS_SF_ADJ into GRADBUF.  Call at the end of
!  LOG_RESCALE_ADJOINT (before SET_OPT_RANGE zeroing). (dkh, 2026-11)
!***********************************************************************
!
      INTEGER :: N, I, J

      IF ( .not. INIT_DONE ) CALL DIAG_OUTPUT_INIT
!$OMP PARALLEL DO
!$OMP+DEFAULT( SHARED )
!$OMP+PRIVATE( N, I, J )
      DO J = 1, JJPAR
      DO I = 1, IIPAR
      DO N = 1, NNEMS
         GRADBUF(N,I,J) = EMS_SF_ADJ(I,J,1,N)
      ENDDO
      ENDDO
      ENDDO
!$OMP END PARALLEL DO

      END SUBROUTINE DIAG_OUTPUT_CAPTURE_GRADIENT

      SUBROUTINE DIAG_OUTPUT_ADD_GF( I, J, GFPHYS, GFLOG )
!
!***********************************************************************
!  Accumulate CO2 flux gradient at gridbox (I,J). (dkh, 2026-11)
!***********************************************************************
!
      INTEGER, INTENT(IN) :: I, J
      REAL*8,  INTENT(IN) :: GFPHYS, GFLOG

      IF ( .not. INIT_DONE ) CALL DIAG_OUTPUT_INIT
      GFBUF(I,J)  = GFBUF(I,J)  + GFPHYS
      GFLBUF(I,J) = GFLBUF(I,J) + GFLOG

      END SUBROUTINE DIAG_OUTPUT_ADD_GF

      SUBROUTINE DIAG_OUTPUT_ADD_COST( ICAT, I, J, VAL )
!
!***********************************************************************
!  Accumulate cost_grid category ICAT at (I,J). (dkh, 2026-11)
!***********************************************************************
!
      INTEGER, INTENT(IN) :: ICAT, I, J
      REAL*8,  INTENT(IN) :: VAL

      IF ( .not. INIT_DONE ) CALL DIAG_OUTPUT_INIT
      IF ( ICAT < 1 .OR. ICAT > 5 ) RETURN
      CBUF(ICAT,I,J) = CBUF(ICAT,I,J) + VAL

      END SUBROUTINE DIAG_OUTPUT_ADD_COST

      SUBROUTINE DIAG_OUTPUT_WRITE_ITER( NC, CF )
!
!***********************************************************************
!  Flush one accepted iteration. (dkh, 2026-11)
!***********************************************************************
!
      INTEGER, INTENT(IN) :: NC
      REAL*8,  INTENT(IN) :: CF
      INTEGER             :: IT, N, I, J, SP, SE
      REAL*8              :: BUF4(NNEMS,IIPAR,JJPAR)
      REAL*8              :: BUF5(4,4,IIPAR,JJPAR)
      REAL*8              :: BUF3(5,IIPAR,JJPAR)
      REAL*8              :: BUF2(IIPAR,JJPAR)
      REAL*8              :: CSUM(5), GN2, GNI, NOPT

      IF ( .not. INIT_DONE ) CALL DIAG_OUTPUT_INIT

      CSUM = 0d0
      GN2  = 0d0
      GNI  = 0d0
      DO J = 1, JJPAR
      DO I = 1, IIPAR
         CSUM(1) = CSUM(1) + CBUF(1,I,J)
         CSUM(2) = CSUM(2) + CBUF(2,I,J)
         CSUM(3) = CSUM(3) + CBUF(3,I,J)
         CSUM(4) = CSUM(4) + CBUF(4,I,J)
         CSUM(5) = CSUM(5) + CBUF(5,I,J)
         DO N = 1, NNEMS
            GN2 = GN2 + GRADBUF(N,I,J)**2
            IF ( ABS(GRADBUF(N,I,J)) > GNI )
     &           GNI = ABS(GRADBUF(N,I,J))
         ENDDO
      ENDDO
      ENDDO
      GN2  = SQRT( GN2 )
      NOPT = DBLE( NNEMS ) * DBLE( IIPAR ) * DBLE( JJPAR )

      !--------------------------- state.nc
      CALL CHK( NF90_OPEN( 'diag_nc/state.nc', NF90_WRITE, ST_NC ),
     &          'open state' )
      CALL CHK( NF90_INQUIRE_DIMENSION( ST_NC, ST_ITER, LEN=IT ),
     &          'inq iter state' )
      IT = IT + 1
      DO N = 1, NNEMS
      DO J = 1, JJPAR
      DO I = 1, IIPAR
         BUF4(N,I,J) = EMS_SF(I,J,1,N)
      ENDDO
      ENDDO
      ENDDO
      CALL CHK( NF90_PUT_VAR( ST_NC, ST_VAR, BUF4,
     &          START=(/ IT, 1, 1, 1 /),
     &          COUNT=(/ 1, NNEMS, IIPAR, JJPAR /) ),
     &          'put state' )
      CALL CHK( NF90_CLOSE( ST_NC ), 'close state' )

      !--------------------------- gradient.nc
      CALL CHK( NF90_OPEN( 'diag_nc/gradient.nc', NF90_WRITE,
     &          GR_NC ), 'open grad' )
      CALL CHK( NF90_INQUIRE_DIMENSION( GR_NC, GR_ITER, LEN=IT ),
     &          'inq iter grad' )
      IT = IT + 1
      CALL CHK( NF90_PUT_VAR( GR_NC, GR_VAR, GRADBUF,
     &          START=(/ IT, 1, 1, 1 /),
     &          COUNT=(/ 1, NNEMS, IIPAR, JJPAR /) ),
     &          'put grad' )
      CALL CHK( NF90_CLOSE( GR_NC ), 'close grad' )

      !--------------------------- emission.nc
      CALL CHK( NF90_OPEN( 'diag_nc/emission.nc', NF90_WRITE,
     &          EM_NC ), 'open emis' )
      CALL CHK( NF90_INQUIRE_DIMENSION( EM_NC, EM_ITER, LEN=IT ),
     &          'inq iter emis' )
      IT = IT + 1
      DO SE = 1, 4
      DO SP = 1, 4
      DO J = 1, JJPAR
      DO I = 1, IIPAR
         BUF5(SP,SE,I,J) = GET_SECTOR_EMISSION( SP, SE, I, J )
      ENDDO
      ENDDO
      ENDDO
      ENDDO
      CALL CHK( NF90_PUT_VAR( EM_NC, EM_VAR, BUF5,
     &          START=(/ IT, 1, 1, 1, 1 /),
     &          COUNT=(/ 1, 4, 4, IIPAR, JJPAR /) ),
     &          'put emis' )
      CALL CHK( NF90_CLOSE( EM_NC ), 'close emis' )

      !--------------------------- cost_grid.nc
      CALL CHK( NF90_OPEN( 'diag_nc/cost_grid.nc', NF90_WRITE,
     &          CG_NC ), 'open cost' )
      CALL CHK( NF90_INQUIRE_DIMENSION( CG_NC, CG_ITER, LEN=IT ),
     &          'inq iter cost' )
      IT = IT + 1
      BUF3 = CBUF
      CALL CHK( NF90_PUT_VAR( CG_NC, CG_VAR, BUF3,
     &          START=(/ IT, 1, 1, 1 /),
     &          COUNT=(/ 1, 5, IIPAR, JJPAR /) ),
     &          'put cost' )
      CALL CHK( NF90_CLOSE( CG_NC ), 'close cost' )

      !--------------------------- c_flux_gradient.nc
      CALL CHK( NF90_OPEN( 'diag_nc/c_flux_gradient.nc', NF90_WRITE,
     &          GF_NC ), 'open gflux' )
      CALL CHK( NF90_INQUIRE_DIMENSION( GF_NC, GF_ITER, LEN=IT ),
     &          'inq iter gflux' )
      IT = IT + 1
      BUF2 = GFBUF
      CALL CHK( NF90_PUT_VAR( GF_NC, GF_PH, BUF2,
     &          START=(/ IT, 1, 1 /),
     &          COUNT=(/ 1, IIPAR, JJPAR /) ),
     &          'put g_f_phys' )
      BUF2 = GFLBUF
      CALL CHK( NF90_PUT_VAR( GF_NC, GF_LG, BUF2,
     &          START=(/ IT, 1, 1 /),
     &          COUNT=(/ 1, IIPAR, JJPAR /) ),
     &          'put g_f_log' )
      CALL CHK( NF90_CLOSE( GF_NC ), 'close gflux' )

      !--------------------------- obs files
      CALL FLUSH_OBS( PN_NC, PN_OBS, PN_T, PN_LO, PN_LA, PN_OB,
     &     PN_SI, PN_DI, PN_ER, PN_WR, PN_SD, 0, 0, 1 )
      CALL FLUSH_OBS( PS_NC, PS_OBS, PS_T, PS_LO, PS_LA, PS_OB,
     &     PS_SI, PS_DI, PS_ER, PS_WR, PS_SD, 0, 0, 2 )
      CALL FLUSH_OBS( PC_NC, PC_OBS, PC_T, PC_LO, PC_LA, PC_OB,
     &     PC_SI, PC_DI, PC_ER, PC_WR, PC_SD, 0, 0, 3 )
      CALL FLUSH_OBS( CX_NC, CX_OBS, CX_T, CX_LO, CX_LA, CX_OB,
     &     CX_SI, CX_DI, CX_ER, CX_WR, CX_SD, CX_AI, CX_FF, 4 )
      CALL FLUSH_SEED( SD_NC, SD_OBS, SD_T, SD_LO, SD_LA, SD_VAR )

      !--------------------------- csv lines
      OPEN( 777, FILE='diag_nc/iteration_metrics.csv',
     &      STATUS='UNKNOWN', POSITION='APPEND', ACTION='WRITE' )
      WRITE( 777, '(I6,9(",",ES16.8))' ) NC, CF, CSUM(1), CSUM(2),
     &     CSUM(3), CSUM(4), CSUM(5), NOPT, GN2, GNI
      CLOSE( 777 )
      OPEN( 778, FILE='diag_nc/evaluations.csv', STATUS='UNKNOWN',
     &      POSITION='APPEND', ACTION='WRITE' )
      WRITE( 778, '(I6,6(",",ES16.8))' ) NC, CF, CSUM(1), CSUM(2),
     &     CSUM(3), CSUM(4), CSUM(5)
      CLOSE( 778 )

      !--------------------------- reset per-iteration buffers
      GRADBUF = 0d0
      GFBUF   = 0d0
      GFLBUF  = 0d0
      CBUF    = 0d0

      END SUBROUTINE DIAG_OUTPUT_WRITE_ITER

      SUBROUTINE FLUSH_OBS( NC, OB, T, LO, LA, OV, SV, DV, EV, WV,
     &                      SD, AI, FF, ITYPE )
!
!***********************************************************************
!  Append buffered obs of type ITYPE to its file. (dkh, 2026-11)
!***********************************************************************
!
      INTEGER, INTENT(OUT) :: NC
      INTEGER, INTENT(IN)  :: OB, T, LO, LA, OV, SV, DV, EV, WV
      INTEGER, INTENT(IN)  :: SD, AI, FF, ITYPE
      INTEGER             :: NO0, N, CNT
      REAL*8              :: SLICE(NOBSMAX)

      CNT = MIN( OCNT(ITYPE), NOBSMAX )
      IF ( CNT <= 0 ) THEN
         OCNT(ITYPE) = 0
         RETURN
      ENDIF
      CALL CHK( NF90_OPEN( 'diag_nc/' // TRIM(FNAME(ITYPE)),
     &          NF90_WRITE, NC ), 'open obs flush' )
      CALL CHK( NF90_INQUIRE_DIMENSION( NC, OB, LEN=NO0 ),
     &          'inq obs len' )
      DO N = 1, CNT
         SLICE(N) = OBUF(N,1,ITYPE)
      ENDDO
      CALL CHK( NF90_PUT_VAR( NC, T, SLICE(1:CNT),
     &          START=(/ NO0+1 /), COUNT=(/ CNT /) ), 'put time' )
      DO N = 1, CNT
         SLICE(N) = OBUF(N,2,ITYPE)
      ENDDO
      CALL CHK( NF90_PUT_VAR( NC, LO, SLICE(1:CNT),
     &          START=(/ NO0+1 /), COUNT=(/ CNT /) ), 'put lon' )
      DO N = 1, CNT
         SLICE(N) = OBUF(N,3,ITYPE)
      ENDDO
      CALL CHK( NF90_PUT_VAR( NC, LA, SLICE(1:CNT),
     &          START=(/ NO0+1 /), COUNT=(/ CNT /) ), 'put lat' )
      DO N = 1, CNT
         SLICE(N) = OBUF(N,4,ITYPE)
      ENDDO
      CALL CHK( NF90_PUT_VAR( NC, OV, SLICE(1:CNT),
     &          START=(/ NO0+1 /), COUNT=(/ CNT /) ), 'put obs' )
      DO N = 1, CNT
         SLICE(N) = OBUF(N,5,ITYPE)
      ENDDO
      CALL CHK( NF90_PUT_VAR( NC, SV, SLICE(1:CNT),
     &          START=(/ NO0+1 /), COUNT=(/ CNT /) ), 'put sim' )
      DO N = 1, CNT
         SLICE(N) = OBUF(N,6,ITYPE)
      ENDDO
      CALL CHK( NF90_PUT_VAR( NC, DV, SLICE(1:CNT),
     &          START=(/ NO0+1 /), COUNT=(/ CNT /) ), 'put diff' )
      DO N = 1, CNT
         SLICE(N) = OBUF(N,7,ITYPE)
      ENDDO
      CALL CHK( NF90_PUT_VAR( NC, EV, SLICE(1:CNT),
     &          START=(/ NO0+1 /), COUNT=(/ CNT /) ), 'put err' )
      DO N = 1, CNT
         SLICE(N) = OBUF(N,8,ITYPE)
      ENDDO
      CALL CHK( NF90_PUT_VAR( NC, WV, SLICE(1:CNT),
     &          START=(/ NO0+1 /), COUNT=(/ CNT /) ), 'put wres' )
      DO N = 1, CNT
         SLICE(N) = OBUF(N,9,ITYPE)
      ENDDO
      CALL CHK( NF90_PUT_VAR( NC, SD, SLICE(1:CNT),
     &          START=(/ NO0+1 /), COUNT=(/ CNT /) ), 'put seed' )
      IF ( AI > 0 ) THEN
         DO N = 1, CNT
            SLICE(N) = OBUF(N,10,ITYPE)
         ENDDO
         CALL CHK( NF90_PUT_VAR( NC, AI, SLICE(1:CNT),
     &             START=(/ NO0+1 /), COUNT=(/ CNT /) ), 'put air' )
         DO N = 1, CNT
            SLICE(N) = OBUF(N,11,ITYPE)
         ENDDO
         CALL CHK( NF90_PUT_VAR( NC, FF, SLICE(1:CNT),
     &             START=(/ NO0+1 /), COUNT=(/ CNT /) ), 'put ff' )
      ENDIF
      CALL CHK( NF90_CLOSE( NC ), 'close obs flush' )
      OCNT(ITYPE) = 0

      END SUBROUTINE FLUSH_OBS

      FUNCTION FNAME( ITYPE ) RESULT( P )
!
!***********************************************************************
!  File name for obs type. (dkh, 2026-11)
!***********************************************************************
!
      INTEGER, INTENT(IN) :: ITYPE
      CHARACTER(LEN=24)   :: P
      IF ( ITYPE == 1 ) THEN
         P = 'p_obs_no2.nc'
      ELSEIF ( ITYPE == 2 ) THEN
         P = 'p_obs_so2.nc'
      ELSEIF ( ITYPE == 3 ) THEN
         P = 'p_obs_co.nc'
      ELSE
         P = 'c_obs_XCO2EN.nc'
      ENDIF
      END FUNCTION FNAME

      SUBROUTINE FLUSH_SEED( NC, OB, T, LO, LA, V )
!
!***********************************************************************
!  Append adjoint-seed records for all types. (dkh, 2026-11)
!***********************************************************************
!
      INTEGER, INTENT(OUT) :: NC
      INTEGER, INTENT(IN)  :: OB, T, LO, LA, V
      INTEGER             :: NO0, N, IT, CNT
      REAL*8              :: SLICE(NOBSMAX)

      CALL CHK( NF90_OPEN( 'diag_nc/adjoint_seed.nc', NF90_WRITE,
     &          NC ), 'open seed' )
      DO IT = 1, 4
         CNT = MIN( OCNT(IT), NOBSMAX )
         IF ( CNT > 0 ) THEN
            CALL CHK( NF90_INQUIRE_DIMENSION( NC, OB, LEN=NO0 ),
     &                'inq seed len' )
            DO N = 1, CNT
               SLICE(N) = OBUF(N,1,IT)
            ENDDO
            CALL CHK( NF90_PUT_VAR( NC, T, SLICE(1:CNT),
     &             START=(/ NO0+1 /), COUNT=(/ CNT /) ),
     &             'put seed time' )
            DO N = 1, CNT
               SLICE(N) = OBUF(N,2,IT)
            ENDDO
            CALL CHK( NF90_PUT_VAR( NC, LO, SLICE(1:CNT),
     &             START=(/ NO0+1 /), COUNT=(/ CNT /) ),
     &             'put seed lon' )
            DO N = 1, CNT
               SLICE(N) = OBUF(N,3,IT)
            ENDDO
            CALL CHK( NF90_PUT_VAR( NC, LA, SLICE(1:CNT),
     &             START=(/ NO0+1 /), COUNT=(/ CNT /) ),
     &             'put seed lat' )
            DO N = 1, CNT
               SLICE(N) = OBUF(N,9,IT)
            ENDDO
            CALL CHK( NF90_PUT_VAR( NC, V, SLICE(1:CNT),
     &             START=(/ NO0+1 /), COUNT=(/ CNT /) ),
     &             'put seed val' )
         ENDIF
         OCNT(IT) = 0
      ENDDO
      CALL CHK( NF90_CLOSE( NC ), 'close seed' )

      END SUBROUTINE FLUSH_SEED

      END MODULE DIAG_OUTPUT_MOD
