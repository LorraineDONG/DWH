      MODULE TROPOMI_SO2_OBS_MOD
!     Fixed form, preprocess as for the other GEOS-Chem .f modules.
!     Call once per UTC model hour, in the adjoint observation driver,
!     with checkpoint mass (kg/box) and matching pressure edges (hPa).
!     Polluted-scenario SO2 total column and matching native AK.
!     Pixel-centre collocation; independent pixel precision errors.
      USE NETCDF
      USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
      IMPLICIT NONE
      PRIVATE
      PUBLIC :: CALC_TROPOMI_SO2_FORCE
      CHARACTER(LEN=*), PARAMETER :: OBS_DIR =
     & '/data2/whdong/GCADJ_2x25global/runs/data/TROPOMI-SO2'
      INTEGER, PARAMETER :: BLOCK = 2048
      REAL*8, PARAMETER :: AVOGADRO = 6.02214076D23
      CONTAINS

      SUBROUTINE CHECK_NC(STATUS,NAME)
      USE ERROR_MOD, ONLY: ERROR_STOP
      INTEGER, INTENT(IN) :: STATUS
      CHARACTER(*), INTENT(IN) :: NAME
      IF (STATUS /= NF90_NOERR) CALL ERROR_STOP(
     & TRIM(NAME)//' '//NF90_STRERROR(STATUS),'TROPOMI_SO2')
      END SUBROUTINE

      SUBROUTINE CALC_TROPOMI_SO2_FORCE(COST_FUNC)
      USE TIME_MOD, ONLY: GET_NYMD,GET_NHMS,GET_JD,
     &                    GET_TAUB,GET_TAU
      USE ERROR_MOD, ONLY: ERROR_STOP
      USE GRID_MOD, ONLY: GET_XEDGE,GET_YEDGE,GET_AREA_M2
      USE PRESSURE_MOD, ONLY: GET_PEDGE
      USE TRACERID_MOD, ONLY: IDTSO2
      USE TRACER_MOD, ONLY: XNUMOL
      USE CHECKPT_MOD, ONLY: CHK_STT
      USE ADJ_ARRAYS_MOD, ONLY: STT_ADJ,N_CALC
#     include "CMN_SIZE"
      REAL*8, INTENT(INOUT) :: COST_FUNC
      CHARACTER(8) :: DATE
      CHARACTER(1024) :: PATH
      CHARACTER(24), PARAMETER :: NAMES(8)=(/
     & 'time                    ','latitude                ',
     & 'longitude               ','so2_column              ',
     & 'so2_column_precision    ','qa_value                ',
     & 'surface_pressure        ','averaging_kernel        '/)
      INTEGER :: F,OD,LD,N,K,ID(8),DIMS(NF90_MAX_VAR_DIMS),ND
      INTEGER :: B,M,V,S,I,J,L,NUM,REJECT,NYMD,NHMS
      INTEGER :: FILL
      INTEGER, ALLOCATABLE :: RAW(:,:)
      REAL*8 :: SC,OFF,DATA(BLOCK,7),START_TIME,LOSS
      REAL*8 :: XL(IIPAR+1),YL(JJPAR+1),PM(LLPAR+1),X,Y
      REAL*8 :: W(LLPAR),DELTA,SIGMA,TERM,AREA(JJPAR)
      REAL*8, ALLOCATABLE :: AK(:),P(:),A(:),BC(:)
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
     & 'Set OBS_DIR to the root containing daily files','TROPOMI_SO2')
      PATH=TRIM(OBS_DIR)//'/TROPOMI_SO2_L2lite_'//
     &     DATE//'.nc'
      IF (IDTSO2<1.OR.IDTSO2>SIZE(CHK_STT,4).OR.
     &    IDTSO2>SIZE(STT_ADJ,4))
     & CALL ERROR_STOP('Invalid SO2 tracer index','TROPOMI_SO2')
      CALL CHECK_NC(NF90_OPEN(PATH,NF90_NOWRITE,F),PATH)
      CALL CHECK_NC(NF90_INQ_DIMID(F,'n_obs',OD),'n_obs')
      CALL CHECK_NC(NF90_INQ_DIMID(F,'n_layer',LD),'n_layer')
      CALL CHECK_NC(NF90_INQUIRE_DIMENSION(F,OD,LEN=N),'n_obs')
      CALL CHECK_NC(NF90_INQUIRE_DIMENSION(F,LD,LEN=K),'n_layer')
      IF (K<2) CALL ERROR_STOP('Invalid n_layer','TROPOMI_SO2')
      DO V=1,8
         CALL CHECK_NC(NF90_INQ_VARID(F,NAMES(V),ID(V)),NAMES(V))
         CALL CHECK_NC(NF90_INQUIRE_VARIABLE(F,ID(V),NDIMS=ND,
     &                 DIMIDS=DIMS),NAMES(V))
         IF (V<=7) THEN
            IF (ND/=1.OR.DIMS(1)/=OD) CALL ERROR_STOP(
     &         'Wrong scalar dimensions: '//NAMES(V),'TROPOMI_SO2')
         ELSE
            IF (ND/=2.OR.DIMS(1)/=LD.OR.DIMS(2)/=OD)
     &         CALL ERROR_STOP('Wrong profile layout','TROPOMI_SO2')
            CALL CHECK_NC(NF90_GET_ATT(F,ID(V),'scale_factor',
     &                    SC),NAMES(V))
            CALL CHECK_NC(NF90_GET_ATT(F,ID(V),'add_offset',
     &                    OFF),NAMES(V))
            CALL CHECK_NC(NF90_GET_ATT(F,ID(V),'_FillValue',
     &                    FILL),NAMES(V))
         ENDIF
      ENDDO
      ALLOCATE(RAW(K,BLOCK),AK(K),P(K),A(K),BC(K))
      CALL READ_COEF('tm5_constant_a',A)
      CALL READ_COEF('tm5_constant_b',BC)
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
         DO V=2,7
            CALL CHECK_NC(NF90_GET_VAR(F,ID(V),DATA(1:M,V),
     &           START=(/B/),COUNT=(/M/)),NAMES(V))
         ENDDO
         IF (.NOT.ANY(DATA(:M,2)>=YL(1).AND.
     &                DATA(:M,2)<=YL(JJPAR+1))) CYCLE
         CALL CHECK_NC(NF90_GET_VAR(F,ID(8),RAW(:,1:M),
     &        START=(/1,B/),COUNT=(/K,M/)),NAMES(8))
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
            IF (SIGMA<=0.OR.DATA(S,7)<=0) CYCLE
            VALID=.NOT.ANY(RAW(:,S)==FILL)
            IF (VALID) THEN
               AK=RAW(:,S)*SC+OFF
               P=A+BC*DATA(S,7)
               DO L=1,LLPAR+1
                  PM(L)=100D0*GET_PEDGE(I,J,L)
               ENDDO
               CALL COLUMN_WEIGHTS(P,AK,DATA(S,7),PM,W,VALID)
            ENDIF
            IF (.NOT.VALID) THEN
               REJECT=REJECT+1
               CYCLE
            ENDIF
            W=W*(XNUMOL(IDTSO2)/AVOGADRO)/AREA(J)
            MODEL=DOT_PRODUCT(W,CHK_STT(I,J,:,IDTSO2))
            DELTA=MODEL-DATA(S,4)
            TERM=DELTA/SIGMA
            IF (.NOT.IEEE_IS_FINITE(TERM)) CALL ERROR_STOP(
     &         'Invalid model residual','TROPOMI_SO2')
            PIXEL_COST=0.5D0*TERM**2
            FORCING=TERM/SIGMA
            LOSS=LOSS+PIXEL_COST
            STT_ADJ(I,J,:,IDTSO2)=STT_ADJ(I,J,:,IDTSO2)+W*FORCING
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
      WRITE(*,*) 'TROPOMI SO2 UTC/date,hour,used,bad profile,J: ',
     &           DATE,NHMS/10000,NUM,REJECT,LOSS
      PERIOD_SUM=PERIOD_SUM+HOURLY
      PERIOD_COUNT=PERIOD_COUNT+HCOUNT
      IF (NUM>0) CALL WRITE_DIAG(NYMD,NHMS,.FALSE.,HOURLY,HCOUNT)
      END SUBROUTINE PROCESS_HOUR
      SUBROUTINE READ_COEF(NAME,VAL)
      CHARACTER(*), INTENT(IN) :: NAME
      REAL*8, INTENT(OUT) :: VAL(:)
      INTEGER :: VID,RANK,AXES(NF90_MAX_VAR_DIMS)
      CALL CHECK_NC(NF90_INQ_VARID(F,NAME,VID),NAME)
      CALL CHECK_NC(NF90_INQUIRE_VARIABLE(F,VID,NDIMS=RANK,
     &              DIMIDS=AXES),NAME)
      IF (RANK/=1.OR.AXES(1)/=LD) CALL ERROR_STOP(
     &     'Invalid coefficient dimensions','TROPOMI_SO2')
      CALL CHECK_NC(NF90_GET_VAR(F,VID,VAL),NAME)
      IF (.NOT.ALL(IEEE_IS_FINITE(VAL)).OR.ANY(ABS(VAL)>1D20))
     & CALL ERROR_STOP('Missing TM5 coefficient','TROPOMI_SO2')
      END SUBROUTINE
      END SUBROUTINE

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
     & 'gc_so2          ','tropomi_so2     ','diff            ',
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

      NAME='gctm.tropomi.so2.YYYYMMDD.hhmm.NN'
      IF (PERIOD) NAME='gctm.tropomi.so2.YYYYMMDD.NN'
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

      SUBROUTINE COLUMN_WEIGHTS(P,AK,PS,PM,W,VALID)
!     Evaluate the kernel on the model pressure grid. The lite file
!     supplies one pressure per AK value. Integrate a piecewise linear
!     AK in pressure; clamp outside the outermost nodes. Integrate
!     only the atmosphere shared by model and retrieval. A model
!     layer is uniform in mixing ratio. W is d(column)/d(partial col).
      REAL*8, INTENT(IN) :: P(:),AK(:),PS,PM(:)
      REAL*8, INTENT(OUT) :: W(:)
      LOGICAL, INTENT(OUT) :: VALID
      INTEGER :: L,K,N
      REAL*8 :: HI,LO,BOT,TOP,SLOPE,MEAN,DP
      N=SIZE(P)
      VALID=.FALSE.
      W=0D0
      IF (.NOT.ALL(IEEE_IS_FINITE(PM))) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(P))) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(AK))) RETURN
      IF (ANY(PM(:SIZE(W))<=PM(2:))) RETURN
      IF (ANY(P(:N-1)<=P(2:)).OR.MINVAL(P)<0D0) RETURN
      IF (MAXVAL(ABS(AK))==0D0) RETURN
      DO L=1,SIZE(W)
         BOT=MIN(PS,PM(L))
         TOP=PM(L+1)
         IF (BOT<=TOP) CYCLE
         DP=PM(L)-TOP
         W(L)=AK(1)*MAX(0D0,BOT-MAX(TOP,P(1)))
     &       +AK(N)*MAX(0D0,MIN(BOT,P(N))-TOP)
         DO K=1,N-1
            HI=MIN(BOT,P(K))
            LO=MAX(TOP,P(K+1))
            IF (HI<=LO) CYCLE
            SLOPE=(AK(K)-AK(K+1))/(P(K)-P(K+1))
            MEAN=AK(K+1)+SLOPE*((HI+LO)*0.5D0-P(K+1))
            W(L)=W(L)+(HI-LO)*MEAN
         ENDDO
         W(L)=W(L)/DP
      ENDDO
      VALID=ANY(W/=0D0)
      END SUBROUTINE
      END MODULE
