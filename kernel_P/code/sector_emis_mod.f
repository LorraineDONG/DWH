      MODULE SECTOR_EMIS_MOD
!
!******************************************************************************
!  Module SECTOR_EMIS_MOD computes sector-based effective emission scaling
!  factors and their adjoints for the 4-sector (energy/industry/
!  residential/transportation) joint NOx/SO2/CO/CO2 inversion.
!
!  13 control variables PER GRIDBOX (field mode, no global scalars):
!     #1-#4 : u_k = ln(sigmaA_k)     activity rate, shared by all species
!              (energy, industry, residential, transportation)
!     #5-#7 : v_ind = ln(phi_industry_{NOx,SO2,CO})   pollutant factors
!     #8-#10: v_res = ln(phi_residential_{NOx,SO2,CO})
!     #11-#13: v_tra = ln(phi_transportation_{NOx,SO2,CO})
!     ENERGY has NO emission-factor control variables (phi_energy = 1).
!
!  Forward effective factors (applied to the CURRENT baseline emission;
!  EMS_SF is in LINEAR space here because the forward run EXP()s it):
!     SF_NOX(I,J,M) = SUM_k FNOX(I,J,k) * sigA(k) * phiN(k)
!     SF_SO2(I,J,M) = SUM_k FSO2(I,J,k) * sigA(k) * phiS(k)
!     SF_CO (I,J,M) = SUM_k FCO (I,J,k) * sigA(k) * phiO(k)
!     SF_CO2(I,J,M) = SUM_k FCO2(I,J,k) * sigA(k)      (no phi for CO2)
!     CO2ff emission  = EMFOSSCO2(I,J) * SF_CO2(I,J,M)
!  where phiX(k) = EMS_SF(I,J,M,IDX(k)) if IDX(k) > 0 else 1d0.
!
!  Adjoint scatter (linear space; LOG_RESCALE_ADJOINT later multiplies
!  by the factors to convert to log space):
!     dJ/dsigA(k) += G * FSP(I,J,k) * phiSP(k)
!     dJ/dphiSP(k)+= G * FSP(I,J,k) * sigA(k)        (k = 2..4 only)
!     dJ/dsigA(k) += G * FCO2(I,J,k)                  (CO2 chain)
!  where G is the adjoint of the effective SF for species SP
!  (for CO2: G = E_CO2_ADJ * EMFOSSCO2, supplied by the caller).
!
!  Per Codex plan v1 (2026-11-06): field-mode 13 params per grid cell,
!  shared activity rates, NO eta, NO J_cons.
!  (dkh, 2026-11)
!******************************************************************************
!
      IMPLICIT NONE

#     include "CMN_SIZE"

      PRIVATE

      !=================================================================
      ! PUBLIC INTERFACES
      !=================================================================
      PUBLIC :: INIT_SECTOR_EMIS
      PUBLIC :: CLEANUP_SECTOR_EMIS
      PUBLIC :: SECTOR_ON
      PUBLIC :: SF_NOX_EFF
      PUBLIC :: SF_SO2_EFF
      PUBLIC :: SF_CO_EFF
      PUBLIC :: SF_CO2_EFF
      PUBLIC :: GET_SECTOR_EMISSION
      PUBLIC :: SECTOR_ADJ_NOX
      PUBLIC :: SECTOR_ADJ_SO2
      PUBLIC :: SECTOR_ADJ_CO
      PUBLIC :: SECTOR_ADJ_CO2

      !=================================================================
      ! MODULE VARIABLES
      !=================================================================
      LOGICAL            :: SECTOR_ON = .FALSE.
      LOGICAL            :: IS_INIT   = .FALSE.
      INTEGER, PARAMETER :: NSEC      = 4

      ! sector mass fractions at each gridbox (I,J,k)
      ! k order: 1=energy, 2=industry, 3=residential, 4=transportation
      REAL*8, ALLOCATABLE :: FNOX(:,:,:)
      REAL*8, ALLOCATABLE :: FSO2(:,:,:)
      REAL*8, ALLOCATABLE :: FCO (:,:,:)
      REAL*8, ALLOCATABLE :: FCO2(:,:,:)
      REAL*8, ALLOCATABLE :: FSUM_N(:,:)
      REAL*8, ALLOCATABLE :: FSUM_S(:,:)
      REAL*8, ALLOCATABLE :: FSUM_O(:,:)
      REAL*8, ALLOCATABLE :: FSUM_C(:,:)

      ! control-variable IDs (resolved in INIT from ADJ_ARRAYS_MOD)
      ! IDA: activity (4); IDN/IDS/IDO: pollutant factors (4 each,
      ! slot 1 = energy stays 0 because energy has no factor)
      INTEGER :: IDA(NSEC)
      INTEGER :: IDN(NSEC)
      INTEGER :: IDS(NSEC)
      INTEGER :: IDO(NSEC)

      CONTAINS

      SUBROUTINE INIT_SECTOR_EMIS
!
!******************************************************************************
!  Subroutine INIT_SECTOR_EMIS reads the sector mass-fraction file and
!  resolves the 13 control-variable IDs.  Sets SECTOR_ON=.TRUE. only if
!  all 4 activity IDs are > 0.  Pollutant-factor IDs may be 0 (then the
!  factor defaults to 1).  DOES NOT set NSECTOR_SCALAR: the optimizer
!  runs in native field mode (13 params per gridbox).
!******************************************************************************
!
      USE ADJ_ARRAYS_MOD, ONLY : IDADJ_SIGA_pow
      USE ADJ_ARRAYS_MOD, ONLY : IDADJ_SIGA_ind
      USE ADJ_ARRAYS_MOD, ONLY : IDADJ_SIGA_res
      USE ADJ_ARRAYS_MOD, ONLY : IDADJ_SIGA_tra
      USE ADJ_ARRAYS_MOD, ONLY : IDADJ_SF_N_ind
      USE ADJ_ARRAYS_MOD, ONLY : IDADJ_SF_N_res
      USE ADJ_ARRAYS_MOD, ONLY : IDADJ_SF_N_tra
      USE ADJ_ARRAYS_MOD, ONLY : IDADJ_SF_S_ind
      USE ADJ_ARRAYS_MOD, ONLY : IDADJ_SF_S_res
      USE ADJ_ARRAYS_MOD, ONLY : IDADJ_SF_S_tra
      USE ADJ_ARRAYS_MOD, ONLY : IDADJ_SF_O_ind
      USE ADJ_ARRAYS_MOD, ONLY : IDADJ_SF_O_res
      USE ADJ_ARRAYS_MOD, ONLY : IDADJ_SF_O_tra
      USE ERROR_MOD,      ONLY : ERROR_STOP

      INTEGER :: IOS, I, J, K, NREAD
      REAL*8  :: FN1, FN2, FN3, FN4
      REAL*8  :: FS1, FS2, FS3, FS4
      REAL*8  :: FO1, FO2, FO3, FO4
      REAL*8  :: FC1, FC2, FC3, FC4

      ! already done?
      IF ( IS_INIT ) RETURN
      IS_INIT = .TRUE.

      ! resolve IDs
      ! activity (k = 1..4 = energy, industry, residential, transportation)
      IDA(1) = IDADJ_SIGA_pow
      IDA(2) = IDADJ_SIGA_ind
      IDA(3) = IDADJ_SIGA_res
      IDA(4) = IDADJ_SIGA_tra
      ! pollutant factors (energy slot = 0: no factor control)
      IDN(1) = 0
      IDN(2) = IDADJ_SF_N_ind
      IDN(3) = IDADJ_SF_N_res
      IDN(4) = IDADJ_SF_N_tra
      IDS(1) = 0
      IDS(2) = IDADJ_SF_S_ind
      IDS(3) = IDADJ_SF_S_res
      IDS(4) = IDADJ_SF_S_tra
      IDO(1) = 0
      IDO(2) = IDADJ_SF_O_ind
      IDO(3) = IDADJ_SF_O_res
      IDO(4) = IDADJ_SF_O_tra

      SECTOR_ON = ( IDA(1) > 0 .and. IDA(2) > 0 .and.
     &              IDA(3) > 0 .and. IDA(4) > 0 )

      IF ( .not. SECTOR_ON ) THEN
         PRINT*, 'INIT_SECTOR_EMIS: sector scaling NOT active ('
     &        //'check 4 activity IDs in input.gcadj)'
         RETURN
      ENDIF

      ! allocate fraction arrays
      ALLOCATE( FNOX( IIPAR, JJPAR, NSEC ), STAT=IOS )
      IF ( IOS /= 0 ) CALL ERROR_STOP(
     &   'INIT_SECTOR_EMIS: FNOX alloc', 'sector_emis_mod.f' )
      ALLOCATE( FSO2( IIPAR, JJPAR, NSEC ), STAT=IOS )
      IF ( IOS /= 0 ) CALL ERROR_STOP(
     &   'INIT_SECTOR_EMIS: FSO2 alloc', 'sector_emis_mod.f' )
      ALLOCATE( FCO ( IIPAR, JJPAR, NSEC ), STAT=IOS )
      IF ( IOS /= 0 ) CALL ERROR_STOP(
     &   'INIT_SECTOR_EMIS: FCO alloc', 'sector_emis_mod.f' )
      ALLOCATE( FCO2( IIPAR, JJPAR, NSEC ), STAT=IOS )
      IF ( IOS /= 0 ) CALL ERROR_STOP(
     &   'INIT_SECTOR_EMIS: FCO2 alloc', 'sector_emis_mod.f' )
      ALLOCATE( FSUM_N( IIPAR, JJPAR ), STAT=IOS )
      ALLOCATE( FSUM_S( IIPAR, JJPAR ), STAT=IOS )
      ALLOCATE( FSUM_O( IIPAR, JJPAR ), STAT=IOS )
      ALLOCATE( FSUM_C( IIPAR, JJPAR ), STAT=IOS )

      FNOX(:,:,:) = 0d0
      FSO2(:,:,:) = 0d0
      FCO (:,:,:) = 0d0
      FCO2(:,:,:) = 0d0
      FSUM_N(:,:) = 0d0
      FSUM_S(:,:) = 0d0
      FSUM_O(:,:) = 0d0
      FSUM_C(:,:) = 0d0

      ! read fraction file (18 cols: i j fN1..4 fS1..4 fO1..4 fC1..4;
      ! k order in file MUST be energy, industry, residential,
      ! transportation)
      OPEN( 710, FILE='./data/SECTOR/sector_fracs.txt',
     &      STATUS='OLD', IOSTAT=IOS )
      IF ( IOS /= 0 ) CALL ERROR_STOP(
     &   'INIT_SECTOR_EMIS: cannot open sector_fracs.txt',
     &   'sector_emis_mod.f' )

      NREAD = 0
      DO
         READ( 710, *, IOSTAT=IOS ) I, J,
     &        FN1, FN2, FN3, FN4,
     &        FS1, FS2, FS3, FS4,
     &        FO1, FO2, FO3, FO4,
     &        FC1, FC2, FC3, FC4
         IF ( IOS < 0 ) EXIT          ! EOF
         IF ( IOS > 0 ) CYCLE         ! skip bad lines
         IF ( I < 1 .or. I > IIPAR ) CYCLE
         IF ( J < 1 .or. J > JJPAR ) CYCLE
         FNOX(I,J,1) = FN1
         FNOX(I,J,2) = FN2
         FNOX(I,J,3) = FN3
         FNOX(I,J,4) = FN4
         FSO2(I,J,1) = FS1
         FSO2(I,J,2) = FS2
         FSO2(I,J,3) = FS3
         FSO2(I,J,4) = FS4
         FCO (I,J,1) = FO1
         FCO (I,J,2) = FO2
         FCO (I,J,3) = FO3
         FCO (I,J,4) = FO4
         FCO2(I,J,1) = FC1
         FCO2(I,J,2) = FC2
         FCO2(I,J,3) = FC3
         FCO2(I,J,4) = FC4
         FSUM_N(I,J) = FN1+FN2+FN3+FN4
         FSUM_S(I,J) = FS1+FS2+FS3+FS4
         FSUM_O(I,J) = FO1+FO2+FO3+FO4
         FSUM_C(I,J) = FC1+FC2+FC3+FC4
         NREAD = NREAD + 1
      ENDDO
      CLOSE( 710 )

      PRINT*, 'INIT_SECTOR_EMIS: sector scaling ACTIVE'
      PRINT*, 'INIT_SECTOR_EMIS: 13 params per gridbox (field mode)'
      PRINT*, 'INIT_SECTOR_EMIS: boxes read from sector_fracs.txt = ',
     &        NREAD
      PRINT*, 'INIT_SECTOR_EMIS: IDA = ', (IDA(K), K=1,NSEC)
      PRINT*, 'INIT_SECTOR_EMIS: IDN = ', (IDN(K), K=1,NSEC)
      PRINT*, 'INIT_SECTOR_EMIS: IDS = ', (IDS(K), K=1,NSEC)
      PRINT*, 'INIT_SECTOR_EMIS: IDO = ', (IDO(K), K=1,NSEC)

      END SUBROUTINE INIT_SECTOR_EMIS

      SUBROUTINE CLEANUP_SECTOR_EMIS
      IF ( ALLOCATED( FNOX ) ) DEALLOCATE( FNOX )
      IF ( ALLOCATED( FSO2 ) ) DEALLOCATE( FSO2 )
      IF ( ALLOCATED( FCO  ) ) DEALLOCATE( FCO  )
      IF ( ALLOCATED( FCO2 ) ) DEALLOCATE( FCO2 )
      IF ( ALLOCATED( FSUM_N ) ) DEALLOCATE( FSUM_N )
      IF ( ALLOCATED( FSUM_S ) ) DEALLOCATE( FSUM_S )
      IF ( ALLOCATED( FSUM_O ) ) DEALLOCATE( FSUM_O )
      IF ( ALLOCATED( FSUM_C ) ) DEALLOCATE( FSUM_C )
      END SUBROUTINE CLEANUP_SECTOR_EMIS

      FUNCTION SF_NOX_EFF( I, J, M ) RESULT( SF )
      USE ADJ_ARRAYS_MOD, ONLY : EMS_SF
      INTEGER, INTENT(IN) :: I, J, M
      REAL*8              :: SF
      INTEGER             :: K
      SF = 0d0
      IF ( .not. SECTOR_ON ) RETURN
      DO K = 1, NSEC
         IF ( IDA(K) > 0 ) THEN
            IF ( IDN(K) > 0 ) THEN
               SF = SF + FNOX(I,J,K) * EXP(EMS_SF(I,J,M,IDA(K)))
     &                         * EXP(EMS_SF(I,J,M,IDN(K)))
            ELSE
               SF = SF + FNOX(I,J,K) * EXP(EMS_SF(I,J,M,IDA(K)))
            ENDIF
         ENDIF
      ENDDO
      END FUNCTION SF_NOX_EFF

      FUNCTION SF_SO2_EFF( I, J, M ) RESULT( SF )
      USE ADJ_ARRAYS_MOD, ONLY : EMS_SF
      INTEGER, INTENT(IN) :: I, J, M
      REAL*8              :: SF
      INTEGER             :: K
      SF = 0d0
      IF ( .not. SECTOR_ON ) RETURN
      DO K = 1, NSEC
         IF ( IDA(K) > 0 ) THEN
            IF ( IDS(K) > 0 ) THEN
               SF = SF + FSO2(I,J,K) * EXP(EMS_SF(I,J,M,IDA(K)))
     &                         * EXP(EMS_SF(I,J,M,IDS(K)))
            ELSE
               SF = SF + FSO2(I,J,K) * EXP(EMS_SF(I,J,M,IDA(K)))
            ENDIF
         ENDIF
      ENDDO
      END FUNCTION SF_SO2_EFF

      FUNCTION SF_CO_EFF( I, J, M ) RESULT( SF )
      USE ADJ_ARRAYS_MOD, ONLY : EMS_SF
      INTEGER, INTENT(IN) :: I, J, M
      REAL*8              :: SF
      INTEGER             :: K
      SF = 0d0
      IF ( .not. SECTOR_ON ) RETURN
      DO K = 1, NSEC
         IF ( IDA(K) > 0 ) THEN
            IF ( IDO(K) > 0 ) THEN
               SF = SF + FCO(I,J,K) * EXP(EMS_SF(I,J,M,IDA(K)))
     &                        * EXP(EMS_SF(I,J,M,IDO(K)))
            ELSE
               SF = SF + FCO(I,J,K) * EXP(EMS_SF(I,J,M,IDA(K)))
            ENDIF
         ENDIF
      ENDDO
      END FUNCTION SF_CO_EFF

      FUNCTION SF_CO2_EFF( I, J, M ) RESULT( SF )
      USE ADJ_ARRAYS_MOD, ONLY : EMS_SF
      INTEGER, INTENT(IN) :: I, J, M
      REAL*8              :: SF
      INTEGER             :: K
      SF = 0d0
      IF ( .not. SECTOR_ON ) RETURN
      DO K = 1, NSEC
         IF ( IDA(K) > 0 )
     &      SF = SF + FCO2(I,J,K) * EXP(EMS_SF(I,J,M,IDA(K)))
      ENDDO
      END FUNCTION SF_CO2_EFF

      FUNCTION GET_SECTOR_EMISSION( ISP, ISEC, I, J ) RESULT( VAL )
!
!***********************************************************************
!  Returns the per-sector emission factor product at gridbox (I,J):
!    NOx/SO2/CO : VAL = f(ISP,I,J,ISEC) * EMS_SF(IDA) * EMS_SF(IDX)
!                 (energy sector IDX=0 -> factor 1)
!    CO2        : VAL = fC(I,J,ISEC) * EMS_SF(IDA)
!  ISP: 1=NOx 2=SO2 3=CO 4=CO2 ; ISEC: 1..4
!  (dkh, 2026-11, WP6 diagnostics)
!***********************************************************************
!
      USE ADJ_ARRAYS_MOD, ONLY : EMS_SF
      INTEGER, INTENT(IN) :: ISP, ISEC, I, J
      REAL*8              :: VAL
      VAL = 0d0
      IF ( .not. SECTOR_ON ) RETURN
      IF ( ISEC .LT. 1 .OR. ISEC .GT. NSEC ) RETURN
      IF ( ISP == 1 ) THEN
         IF ( IDA(ISEC) > 0 ) THEN
            IF ( IDN(ISEC) > 0 ) THEN
               VAL = FNOX(I,J,ISEC) * EXP(EMS_SF(I,J,1,IDA(ISEC)))
     &                     * EXP(EMS_SF(I,J,1,IDN(ISEC)))
            ELSE
               VAL = FNOX(I,J,ISEC) * EXP(EMS_SF(I,J,1,IDA(ISEC)))
            ENDIF
         ENDIF
      ELSEIF ( ISP == 2 ) THEN
         IF ( IDA(ISEC) > 0 ) THEN
            IF ( IDS(ISEC) > 0 ) THEN
               VAL = FSO2(I,J,ISEC) * EXP(EMS_SF(I,J,1,IDA(ISEC)))
     &                     * EXP(EMS_SF(I,J,1,IDS(ISEC)))
            ELSE
               VAL = FSO2(I,J,ISEC) * EXP(EMS_SF(I,J,1,IDA(ISEC)))
            ENDIF
         ENDIF
      ELSEIF ( ISP == 3 ) THEN
         IF ( IDA(ISEC) > 0 ) THEN
            IF ( IDO(ISEC) > 0 ) THEN
               VAL = FCO(I,J,ISEC) * EXP(EMS_SF(I,J,1,IDA(ISEC)))
     &                     * EXP(EMS_SF(I,J,1,IDO(ISEC)))
            ELSE
               VAL = FCO(I,J,ISEC) * EXP(EMS_SF(I,J,1,IDA(ISEC)))
            ENDIF
         ENDIF
      ELSEIF ( ISP == 4 ) THEN
         IF ( IDA(ISEC) > 0 )
     &      VAL = FCO2(I,J,ISEC) * EXP(EMS_SF(I,J,1,IDA(ISEC)))
      ENDIF
      END FUNCTION GET_SECTOR_EMISSION

      SUBROUTINE SECTOR_ADJ_NOX( I, J, M, G )
      USE ADJ_ARRAYS_MOD, ONLY : EMS_SF, EMS_SF_ADJ
      INTEGER, INTENT(IN) :: I, J, M
      REAL*8,  INTENT(IN) :: G
      INTEGER             :: K
      IF ( .not. SECTOR_ON ) RETURN
      IF ( FSUM_N(I,J) <= 0d0 ) RETURN
      IF ( G == 0d0 ) RETURN
      DO K = 1, NSEC
         IF ( IDA(K) > 0 ) THEN
            IF ( IDN(K) > 0 ) THEN
               EMS_SF_ADJ(I,J,M,IDA(K)) = EMS_SF_ADJ(I,J,M,IDA(K))
     &                        + G * FNOX(I,J,K)
     &                          * EXP(EMS_SF(I,J,M,IDA(K)))
     &                          * EXP(EMS_SF(I,J,M,IDN(K)))
               EMS_SF_ADJ(I,J,M,IDN(K)) = EMS_SF_ADJ(I,J,M,IDN(K))
     &                        + G * FNOX(I,J,K)
     &                          * EXP(EMS_SF(I,J,M,IDA(K)))
     &                          * EXP(EMS_SF(I,J,M,IDN(K)))
            ELSE
               EMS_SF_ADJ(I,J,M,IDA(K)) = EMS_SF_ADJ(I,J,M,IDA(K))
     &                        + G * FNOX(I,J,K)
     &                          * EXP(EMS_SF(I,J,M,IDA(K)))
            ENDIF
         ENDIF
      ENDDO
      END SUBROUTINE SECTOR_ADJ_NOX

      SUBROUTINE SECTOR_ADJ_SO2( I, J, M, G )
      USE ADJ_ARRAYS_MOD, ONLY : EMS_SF, EMS_SF_ADJ
      INTEGER, INTENT(IN) :: I, J, M
      REAL*8,  INTENT(IN) :: G
      INTEGER             :: K
      IF ( .not. SECTOR_ON ) RETURN
      IF ( FSUM_S(I,J) <= 0d0 ) RETURN
      IF ( G == 0d0 ) RETURN
      DO K = 1, NSEC
         IF ( IDA(K) > 0 ) THEN
            IF ( IDS(K) > 0 ) THEN
               EMS_SF_ADJ(I,J,M,IDA(K)) = EMS_SF_ADJ(I,J,M,IDA(K))
     &                        + G * FSO2(I,J,K)
     &                          * EXP(EMS_SF(I,J,M,IDA(K)))
     &                          * EXP(EMS_SF(I,J,M,IDS(K)))
               EMS_SF_ADJ(I,J,M,IDS(K)) = EMS_SF_ADJ(I,J,M,IDS(K))
     &                        + G * FSO2(I,J,K)
     &                          * EXP(EMS_SF(I,J,M,IDA(K)))
     &                          * EXP(EMS_SF(I,J,M,IDS(K)))
            ELSE
               EMS_SF_ADJ(I,J,M,IDA(K)) = EMS_SF_ADJ(I,J,M,IDA(K))
     &                        + G * FSO2(I,J,K)
     &                          * EXP(EMS_SF(I,J,M,IDA(K)))
            ENDIF
         ENDIF
      ENDDO
      END SUBROUTINE SECTOR_ADJ_SO2

      SUBROUTINE SECTOR_ADJ_CO( I, J, M, G )
      USE ADJ_ARRAYS_MOD, ONLY : EMS_SF, EMS_SF_ADJ
      INTEGER, INTENT(IN) :: I, J, M
      REAL*8,  INTENT(IN) :: G
      INTEGER             :: K
      IF ( .not. SECTOR_ON ) RETURN
      IF ( FSUM_O(I,J) <= 0d0 ) RETURN
      IF ( G == 0d0 ) RETURN
      DO K = 1, NSEC
         IF ( IDA(K) > 0 ) THEN
            IF ( IDO(K) > 0 ) THEN
               EMS_SF_ADJ(I,J,M,IDA(K)) = EMS_SF_ADJ(I,J,M,IDA(K))
     &                        + G * FCO(I,J,K)
     &                          * EXP(EMS_SF(I,J,M,IDA(K)))
     &                          * EXP(EMS_SF(I,J,M,IDO(K)))
               EMS_SF_ADJ(I,J,M,IDO(K)) = EMS_SF_ADJ(I,J,M,IDO(K))
     &                        + G * FCO(I,J,K)
     &                          * EXP(EMS_SF(I,J,M,IDA(K)))
     &                          * EXP(EMS_SF(I,J,M,IDO(K)))
            ELSE
               EMS_SF_ADJ(I,J,M,IDA(K)) = EMS_SF_ADJ(I,J,M,IDA(K))
     &                        + G * FCO(I,J,K)
     &                          * EXP(EMS_SF(I,J,M,IDA(K)))
            ENDIF
         ENDIF
      ENDDO
      END SUBROUTINE SECTOR_ADJ_CO

      SUBROUTINE SECTOR_ADJ_CO2( I, J, M, G )
!
!******************************************************************************
!  Adjoint of SF_CO2 = SUM_k FCO2(k) * sigA(k).
!  Caller passes G = E_CO2_ADJ * EMFOSSCO2 (linear space).
!  Scatter: dJ/dsigA(k) += G * FCO2(I,J,k)
!  (LOG_RESCALE_ADJOINT later multiplies by sigA(k) -> log space.)
!******************************************************************************
!
      USE ADJ_ARRAYS_MOD, ONLY : EMS_SF, EMS_SF_ADJ
      INTEGER, INTENT(IN) :: I, J, M
      REAL*8,  INTENT(IN) :: G
      INTEGER             :: K
      IF ( .not. SECTOR_ON ) RETURN
      IF ( FSUM_C(I,J) <= 0d0 ) RETURN
      IF ( G == 0d0 ) RETURN
      DO K = 1, NSEC
         IF ( IDA(K) > 0 )
     &      EMS_SF_ADJ(I,J,M,IDA(K)) = EMS_SF_ADJ(I,J,M,IDA(K))
     &                                 + G * FCO2(I,J,K)
     &                          * EXP(EMS_SF(I,J,M,IDA(K)))
      ENDDO
      END SUBROUTINE SECTOR_ADJ_CO2

      END MODULE SECTOR_EMIS_MOD
