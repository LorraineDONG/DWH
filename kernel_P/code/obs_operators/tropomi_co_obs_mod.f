      MODULE TROPOMI_CO_OBS_MOD
!     Fixed form, preprocess as for the other GEOS-Chem .f modules.
!     Call once per UTC model hour, in the adjoint observation driver,
!     with checkpoint mass (kg/box) and matching pressure edges (hPa).
!     Assumes native dimensionless partial-column AK (S5P >=02.04).
!     Pixel-centre collocation; independent pixel precision errors.
      USE NETCDF
      USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
      IMPLICIT NONE
      PRIVATE
      PUBLIC :: CALC_TROPOMI_CO_FORCE
      CHARACTER(LEN=*), PARAMETER :: OBS_DIR =
     & '/data2/whdong/GCADJ_2x25global/runs/data/TROPOMI-CO'
      INTEGER, PARAMETER :: BLOCK = 2048
      REAL*8, PARAMETER :: KG_PER_MOL = 0.0280101D0
      CONTAINS

      SUBROUTINE CHECK_NC(STATUS,NAME)
      USE ERROR_MOD, ONLY: ERROR_STOP
      INTEGER, INTENT(IN) :: STATUS
      CHARACTER(*), INTENT(IN) :: NAME
      IF (STATUS /= NF90_NOERR) CALL ERROR_STOP(
     & TRIM(NAME)//' '//NF90_STRERROR(STATUS),'TROPOMI_CO')
      END SUBROUTINE

      SUBROUTINE CALC_TROPOMI_CO_FORCE(COST_FUNC,ICO)
      USE TIME_MOD, ONLY: GET_NYMD,GET_NHMS,GET_JD,
     &                    GET_TAUB,GET_TAU
      USE ERROR_MOD, ONLY: ERROR_STOP
      USE GRID_MOD, ONLY: GET_XEDGE,GET_YEDGE,GET_AREA_M2
      USE PRESSURE_MOD, ONLY: GET_PEDGE
      USE CHECKPT_MOD, ONLY: CHK_STT
      USE ADJ_ARRAYS_MOD, ONLY: STT_ADJ,N_CALC
#     include "CMN_SIZE"
      REAL*8, INTENT(INOUT) :: COST_FUNC
      INTEGER, INTENT(IN) :: ICO
      CHARACTER(8) :: DATE
      CHARACTER(1024) :: PATH
      CHARACTER(24), PARAMETER :: NAMES(8)=(/
     & 'time                    ','latitude                ',
     & 'longitude               ','co_column               ',
     & 'co_column_precision     ','qa_value                ',
     & 'column_averaging_kernel ','pressure_levels         '/)
      INTEGER :: F,OD,LD,N,K,ID(8),DIMS(NF90_MAX_VAR_DIMS),ND
      INTEGER :: B,M,V,S,I,J,L,U,NUM,REJECT,NYMD,NHMS
      INTEGER :: FILL(2)
      INTEGER, ALLOCATABLE :: RAW(:,:,:)
      REAL*8 :: SC(2),OFF(2),DATA(BLOCK,6),START_TIME,LOSS
      REAL*8 :: XL(IIPAR+1),YL(JJPAR+1),PM(LLPAR+1),X,Y
      REAL*8 :: W(LLPAR),DELTA,SIGMA,TERM,AREA(JJPAR)
      REAL*8, ALLOCATABLE :: AK(:),P(:)
      LOGICAL :: VALID,AT_START
      REAL*8 :: MODEL,PIXEL_COST,FORCING
      REAL*8, ALLOCATABLE :: HOURLY(:,:,:)
      INTEGER, ALLOCATABLE :: HCOUNT(:,:)
      REAL*8, ALLOCATABLE, SAVE :: PERIOD_SUM(:,:,:)
      INTEGER, ALLOCATABLE, SAVE :: PERIOD_COUNT(:,:)
      INTEGER, SAVE :: DIAG_ITER=-HUGE(1)

      NHMS=GET_NHMS()
      NYMD=GET_NYMD()
      AT_START=ABS(GET_TAUB()-GET_TAU())<1D-6
      IF (.NOT.ALLOCATED(PERIOD_COUNT)) THEN
         ALLOCATE(PERIOD_COUNT(IIPAR,JJPAR))
         ALLOCATE(PERIOD_SUM(IIPAR,JJPAR,5))
         DIAG_ITER=-HUGE(1)
      ENDIF
      IF (DIAG_ITER/=N_CALC) THEN
         PERIOD_SUM=0D0
         PERIOD_COUNT=0
         DIAG_ITER=N_CALC
      ENDIF
      IF (MOD(NHMS,10000)==0) THEN
         CALL PROCESS_HOUR
      ENDIF
      IF (AT_START) THEN
         CALL WRITE_DIAG(NYMD,NHMS,.TRUE.,PERIOD_SUM,PERIOD_COUNT)
         DEALLOCATE(PERIOD_SUM,PERIOD_COUNT)
      ENDIF
      CONTAINS

      SUBROUTINE PROCESS_HOUR
      ALLOCATE(HOURLY(IIPAR,JJPAR,5),HCOUNT(IIPAR,JJPAR))
      HOURLY=0D0
      HCOUNT=0
      WRITE(DATE,'(I8.8)') NYMD
      IF (LEN_TRIM(OBS_DIR)==0) CALL ERROR_STOP(
     & 'Set OBS_DIR to the root containing YYYYMM','TROPOMI_CO')
      PATH=TRIM(OBS_DIR)//'/TROPOMI_CO_L2lite_'//DATE//'.nc'
      IF (ICO<1.OR.ICO>SIZE(CHK_STT,4).OR.ICO>SIZE(STT_ADJ,4))
     & CALL ERROR_STOP('Invalid CO tracer index','TROPOMI_CO')
      CALL CHECK_NC(NF90_OPEN(PATH,NF90_NOWRITE,F),PATH)
      CALL CHECK_NC(NF90_INQ_DIMID(F,'n_obs',OD),'n_obs')
      CALL CHECK_NC(NF90_INQ_DIMID(F,'n_layer',LD),'n_layer')
      CALL CHECK_NC(NF90_INQUIRE_DIMENSION(F,OD,LEN=N),'n_obs')
      CALL CHECK_NC(NF90_INQUIRE_DIMENSION(F,LD,LEN=K),'n_layer')
      IF (K<2) CALL ERROR_STOP('Invalid n_layer','TROPOMI_CO')
      DO V=1,8
         CALL CHECK_NC(NF90_INQ_VARID(F,NAMES(V),ID(V)),NAMES(V))
         CALL CHECK_NC(NF90_INQUIRE_VARIABLE(F,ID(V),NDIMS=ND,
     &                 DIMIDS=DIMS),NAMES(V))
         IF (V<=6) THEN
            IF (ND/=1.OR.DIMS(1)/=OD) CALL ERROR_STOP(
     &         'Wrong scalar dimensions: '//NAMES(V),'TROPOMI_CO')
         ELSE
            IF (ND/=2.OR.DIMS(1)/=LD.OR.DIMS(2)/=OD)
     &         CALL ERROR_STOP('Wrong profile layout','TROPOMI_CO')
            U=V-6
            CALL CHECK_NC(NF90_GET_ATT(F,ID(V),'scale_factor',
     &                    SC(U)),NAMES(V))
            CALL CHECK_NC(NF90_GET_ATT(F,ID(V),'add_offset',
     &                    OFF(U)),NAMES(V))
            CALL CHECK_NC(NF90_GET_ATT(F,ID(V),'_FillValue',
     &                    FILL(U)),NAMES(V))
         ENDIF
      ENDDO
      ALLOCATE(RAW(K,BLOCK,2),AK(K),P(K))
      DO I=1,IIPAR+1
         XL(I)=GET_XEDGE(I)
      ENDDO
      DO J=1,JJPAR+1
         YL(J)=GET_YEDGE(J)
      ENDDO
      DO J=1,JJPAR
         AREA(J)=GET_AREA_M2(J)
      ENDDO
      START_TIME=DNINT((GET_JD(NYMD,0)-GET_JD(19700101,0))
     &           *86400D0)+3600D0*(NHMS/10000)
      NUM=0
      REJECT=0
      LOSS=0D0
      DO B=1,N,BLOCK
         M=MIN(BLOCK,N-B+1)
         CALL CHECK_NC(NF90_GET_VAR(F,ID(1),DATA(1:M,1),
     &        START=(/B/),COUNT=(/M/)),NAMES(1))
         IF (.NOT.ANY(DATA(:M,1)>=START_TIME.AND.
     &       DATA(:M,1)<START_TIME+3600D0)) CYCLE
         DO V=2,6
            CALL CHECK_NC(NF90_GET_VAR(F,ID(V),DATA(1:M,V),
     &           START=(/B/),COUNT=(/M/)),NAMES(V))
         ENDDO
         IF (.NOT.ANY(DATA(:M,2)>=YL(1).AND.
     &                DATA(:M,2)<=YL(JJPAR+1))) CYCLE
         DO U=1,2
            CALL CHECK_NC(NF90_GET_VAR(F,ID(6+U),RAW(:,1:M,U),
     &           START=(/1,B/),COUNT=(/K,M/)),NAMES(6+U))
         ENDDO
         DO S=1,M
            IF (.NOT.ALL(IEEE_IS_FINITE(DATA(S,:)))) CYCLE
            IF (DATA(S,1)<START_TIME.OR.
     &          DATA(S,1)>=START_TIME+3600D0) CYCLE
            IF (DATA(S,6)<0.5D0.OR.DATA(S,6)>1D0) CYCLE
            X=XL(1)+MODULO(DATA(S,3)-XL(1),360D0)
            Y=DATA(S,2)
            I=BIN(XL,X)
            J=BIN(YL,Y)
            IF (I==0.OR.J==0) CYCLE
            SIGMA=DATA(S,5)
            IF (SIGMA<=0.OR.DATA(S,4)<=0) CYCLE
            VALID=.TRUE.
            DO U=1,2
               IF (ANY(RAW(:,S,U)==FILL(U))) VALID=.FALSE.
            ENDDO
            IF (VALID) THEN
               AK=RAW(:,S,1)*SC(1)+OFF(1)
               P=RAW(:,S,2)*SC(2)+OFF(2)
               DO L=1,LLPAR+1
                  PM(L)=100D0*GET_PEDGE(I,J,L)
               ENDDO
               CALL COLUMN_WEIGHTS(P,AK,PM,W,VALID)
            ENDIF
            IF (.NOT.VALID) THEN
               REJECT=REJECT+1
               CYCLE
            ENDIF
            W=W/(AREA(J)*KG_PER_MOL)
            MODEL=DOT_PRODUCT(W,CHK_STT(I,J,:,ICO))
            DELTA=MODEL-DATA(S,4)
            TERM=DELTA/SIGMA
            IF (.NOT.IEEE_IS_FINITE(TERM)) CALL ERROR_STOP(
     &         'Invalid model residual','TROPOMI_CO')
            PIXEL_COST=0.5D0*TERM**2
            FORCING=TERM/SIGMA
            LOSS=LOSS+PIXEL_COST
            STT_ADJ(I,J,:,ICO)=STT_ADJ(I,J,:,ICO)+W*FORCING
            HOURLY(I,J,1)=HOURLY(I,J,1)+MODEL
            HOURLY(I,J,2)=HOURLY(I,J,2)+DATA(S,4)
            HOURLY(I,J,3)=HOURLY(I,J,3)+DELTA
            HOURLY(I,J,4)=HOURLY(I,J,4)+FORCING
            HOURLY(I,J,5)=HOURLY(I,J,5)+PIXEL_COST
            HCOUNT(I,J)=HCOUNT(I,J)+1
            NUM=NUM+1
         ENDDO
      ENDDO
      CALL CHECK_NC(NF90_CLOSE(F),PATH)
      COST_FUNC=COST_FUNC+LOSS
      WRITE(*,*) 'TROPOMI CO UTC/date,hour,used,bad profile,J: ',
     &           DATE,NHMS/10000,NUM,REJECT,LOSS
      PERIOD_SUM=PERIOD_SUM+HOURLY
      PERIOD_COUNT=PERIOD_COUNT+HCOUNT
      IF (NUM>0) CALL WRITE_DIAG(NYMD,NHMS,.FALSE.,HOURLY,HCOUNT)
      END SUBROUTINE PROCESS_HOUR
      END SUBROUTINE CALC_TROPOMI_CO_FORCE

      SUBROUTINE WRITE_DIAG(NYMD,NHMS,PERIOD,TOTAL,COUNT)
      USE ADJ_ARRAYS_MOD, ONLY: N_CALC,EXPAND_NAME
      USE DIRECTORY_ADJ_MOD, ONLY: DIAGADJ_DIR
      USE GRID_MOD, ONLY: GET_XEDGE,GET_YEDGE
      USE TIME_MOD, ONLY: EXPAND_DATE
      INTEGER, INTENT(IN) :: NYMD,NHMS,COUNT(:,:)
      LOGICAL, INTENT(IN) :: PERIOD
      REAL*8, INTENT(IN) :: TOTAL(:,:,:)
      CHARACTER(255) :: NAME
      CHARACTER(:), ALLOCATABLE :: FILE_NAME,DIR
      CHARACTER(16), PARAMETER :: VARS(5)=(/
     & 'gc_co           ','tropomi_co      ','diff            ',
     & 'forcing         ','cost            '/)
      CHARACTER(64), PARAMETER :: DESCRIPTIONS(5) =
     & [CHARACTER(64) ::
     & 'Mean GEOS-Chem column after applying the TROPOMI kernel',
     & 'Mean TROPOMI observed column',
     & 'Mean GEOS-Chem minus observed column',
     & 'Sum of pixel residual divided by precision squared',
     & 'Sum of pixel cost contributions']
      CHARACTER(8), PARAMETER :: UNITS(5)=(/
     & 'mol m-2 ','mol m-2 ','mol m-2 ','m2 mol-1','1       '/)
      INTEGER :: NC,DX,DY,VX,VY,VC,VID(5),I,J,V,NX,NY
      REAL*8 :: LON(SIZE(COUNT,1)),LAT(SIZE(COUNT,2))
      REAL*8 :: FIELD(SIZE(COUNT,1),SIZE(COUNT,2))

      NAME='gctm.tropomi.co.YYYYMMDD.hhmm.NN'
      IF (PERIOD) NAME='gctm.tropomi.co.YYYYMMDD.NN'
      CALL EXPAND_DATE(NAME,NYMD,NHMS)
      CALL EXPAND_NAME(NAME,N_CALC)
      DIR=TRIM(DIAGADJ_DIR)
      IF (LEN(DIR)>0) THEN
         IF (DIR(LEN(DIR):)/='/') DIR=DIR//'/'
      ENDIF
      FILE_NAME=DIR//TRIM(NAME)//'.nc'

      NX=SIZE(COUNT,1)
      NY=SIZE(COUNT,2)
      DO I=1,NX
         LON(I)=0.5D0*(GET_XEDGE(I)+GET_XEDGE(I+1))
      ENDDO
      DO J=1,NY
         LAT(J)=0.5D0*(GET_YEDGE(J)+GET_YEDGE(J+1))
      ENDDO
      CALL CHECK_NC(NF90_CREATE(FILE_NAME,NF90_CLOBBER,NC),
     &              FILE_NAME)
      CALL CHECK_NC(NF90_DEF_DIM(NC,'lon',NX,DX),'lon')
      CALL CHECK_NC(NF90_DEF_DIM(NC,'lat',NY,DY),'lat')
      CALL CHECK_NC(NF90_DEF_VAR(NC,'lon',NF90_DOUBLE,(/DX/),VX),
     &              'lon')
      CALL CHECK_NC(NF90_DEF_VAR(NC,'lat',NF90_DOUBLE,(/DY/),VY),
     &              'lat')
      CALL CHECK_NC(NF90_PUT_ATT(NC,VX,'units','degrees_east'),
     &              'lon units')
      CALL CHECK_NC(NF90_PUT_ATT(NC,VY,'units','degrees_north'),
     &              'lat units')
      CALL CHECK_NC(NF90_DEF_VAR(NC,'count',NF90_INT,(/DX,DY/),VC),
     &              'count')
      CALL CHECK_NC(NF90_PUT_ATT(NC,VC,'units','1'),'count units')
      CALL CHECK_NC(NF90_PUT_ATT(NC,VC,'long_name',
     &              'Number of pixels used in the cost function'),
     &              'count long_name')
      DO V=1,SIZE(VARS)
         CALL CHECK_NC(NF90_DEF_VAR(NC,TRIM(VARS(V)),NF90_DOUBLE,
     &                 (/DX,DY/),VID(V)),VARS(V))
         CALL CHECK_NC(NF90_PUT_ATT(NC,VID(V),'long_name',
     &                 TRIM(DESCRIPTIONS(V))),VARS(V))
         CALL CHECK_NC(NF90_PUT_ATT(NC,VID(V),'units',
     &                 TRIM(UNITS(V))),VARS(V))
         IF (V<=3) THEN
            CALL CHECK_NC(NF90_PUT_ATT(NC,VID(V),'_FillValue',
     &                    NF90_FILL_DOUBLE),VARS(V))
         ENDIF
      ENDDO
      CALL CHECK_NC(NF90_ENDDEF(NC),FILE_NAME)
      CALL CHECK_NC(NF90_PUT_VAR(NC,VX,LON),'lon')
      CALL CHECK_NC(NF90_PUT_VAR(NC,VY,LAT),'lat')
      CALL CHECK_NC(NF90_PUT_VAR(NC,VC,COUNT),'count')
      DO V=1,SIZE(VARS)
         IF (V<=3) THEN
            FIELD=NF90_FILL_DOUBLE
            WHERE (COUNT>0)
               FIELD=TOTAL(:,:,V)/MAX(COUNT,1)
            END WHERE
         ELSE
            FIELD=TOTAL(:,:,V)
         ENDIF
         CALL CHECK_NC(NF90_PUT_VAR(NC,VID(V),FIELD),VARS(V))
      ENDDO
      CALL CHECK_NC(NF90_CLOSE(NC),FILE_NAME)
      WRITE(*,*) 'TROPOMI diagnostic: ',FILE_NAME
      END SUBROUTINE WRITE_DIAG

      INTEGER FUNCTION BIN(EDGES,X)
!     Half-open grid cell; binary search on increasing local edges.
      REAL*8, INTENT(IN) :: EDGES(:),X
      INTEGER :: LO,HI,MID
      BIN=0
      LO=1
      HI=SIZE(EDGES)
      IF (X<EDGES(LO).OR.X>=EDGES(HI)) RETURN
      DO WHILE (HI-LO>1)
         MID=(LO+HI)/2
         IF (X<EDGES(MID)) THEN
            HI=MID
         ELSE
            LO=MID
         ENDIF
      ENDDO
      BIN=LO
      END FUNCTION

      SUBROUTINE COLUMN_WEIGHTS(P,AK,PM,W,VALID)
!     Overlap in Pa, uniform mixing ratio within each model layer.
!     Top retrieval edge follows HARP S5P_L2_CO (0.001 Pa).
!     Integrate shared pressure range. When the satellite surface
!     is deeper, extend bottom-model-layer mixing ratio to it.
      REAL*8, INTENT(IN) :: P(:),AK(:),PM(:)
      REAL*8, INTENT(OUT) :: W(:)
      LOGICAL, INTENT(OUT) :: VALID
      INTEGER :: K,L,N,STEP,IDX
      REAL*8 :: BOT,TOP,OVER,DP
      VALID=.FALSE.
      W=0D0
      N=SIZE(P)
      IF (.NOT.ALL(IEEE_IS_FINITE(PM))) RETURN
      IF (ANY(PM(:SIZE(W))<=PM(2:))) RETURN
      IF (MINVAL(P)<=0.001D0.OR.MAXVAL(ABS(AK))==0D0) RETURN
      STEP=1
      IDX=1
      IF (P(1)<P(N)) THEN
         STEP=-1
         IDX=N
      ENDIF
      L=1
      DO K=1,N
         BOT=P(IDX)
         TOP=0.001D0
         IF (K<N) TOP=P(IDX+STEP)
         IF (BOT<=TOP) RETURN
         IF (BOT>PM(1)) W(1)=W(1)+AK(IDX)*
     &      (BOT-MAX(TOP,PM(1)))/(PM(1)-PM(2))
         DO WHILE (L<=SIZE(W))
            IF (PM(L+1)>=BOT) THEN
               L=L+1
               CYCLE
            ENDIF
            IF (PM(L)<=TOP) EXIT
            DP=PM(L)-PM(L+1)
            OVER=MIN(BOT,PM(L))-MAX(TOP,PM(L+1))
            W(L)=W(L)+AK(IDX)*MAX(0D0,OVER)/DP
            IF (PM(L+1)<TOP) EXIT
            L=L+1
         ENDDO
         IDX=IDX+STEP
      ENDDO
      VALID=ANY(W/=0D0)
      END SUBROUTINE
      END MODULE
