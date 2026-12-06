!==============================================================================
! Module State_Io_Mod  (code_D2 variant: log-space EMS_SF, no EXP)
!
! Reads the external-optimizer state vector x (log-space, NNEMS x IIPAR x JJPAR
! flattened) from diag_nc/x_state.bin and sets EMS_SF = x  directly in log
! space.  This matches code_D2's LOG_OPT forward path, where
! modified/geos_chem_mod.F (inside `#if defined(LOG_OPT)`) applies
! EMS_SF = EXP(EMS_SF) before the forward emissions, so the read-back must
! leave EMS_SF in log space (no EXP here) to avoid a double EXP.
!
! If the file is absent (or cannot be read), it falls back to
! EMS_SF = LOG(EMS_SF_DEFAULT), preserving the SET_LOG_SF behaviour for the
! G4 / FD / reference runs unchanged.
!
! File format (written by Python):
!   direct-access unformatted, ONE record of NNEMS*IIPAR*JJPAR REAL*8,
!   BIG-ENDIAN byte order (to match the ifort `-convert big_endian` build),
!   flattened order (n slowest, i fastest):
!     x[(n-1)*Ncell + (j-1)*IIPAR + (i-1)] = log( EMS_SF(i,j,1,n) )
!   with Ncell = IIPAR*JJPAR, n = 1..NNEMS, j = 1..JJPAR, i = 1..IIPAR.
!==============================================================================
      MODULE STATE_IO_MOD

      IMPLICIT NONE
      PRIVATE

      PUBLIC :: READ_STATE_BIN

      ! Unit number for x_state.bin (785 = qadv_tape, 786 = xmass_tape)
      INTEGER, PARAMETER :: XST_LUN = 787

      CONTAINS

      SUBROUTINE READ_STATE_BIN
!
!*****************************************************************************
!  Read the log-space control vector from diag_nc/x_state.bin and set
!  EMS_SF(I,J,1,N) = x  (log space).  If the file does not exist or cannot
!  be read, fall back to LOG(EMS_SF_DEFAULT) for all (I,J,M,N).  (2026-11)
!*****************************************************************************
!
      ! References to F90 modules
      USE ADJ_ARRAYS_MOD, ONLY : EMS_SF, EMS_SF_DEFAULT
      USE ADJ_ARRAYS_MOD, ONLY : NNEMS,   MMSCL

#     include "CMN_SIZE"       ! IIPAR, JJPAR

      ! Local variables
      LOGICAL             :: HAS
      INTEGER             :: I, J, M, N, IDX, NTOT, RECL, IOS
      REAL*8, ALLOCATABLE :: XBUF(:)

      !=================================================================
      ! READ_STATE_BIN begins here!
      !=================================================================

      INQUIRE( FILE='diag_nc/x_state.bin', EXIST=HAS )

      IF ( HAS ) THEN

         NTOT = NNEMS * IIPAR * JJPAR
         ALLOCATE( XBUF( NTOT ), STAT=IOS )
         IF ( IOS .EQ. 0 ) THEN

            INQUIRE( IOLENGTH=RECL ) XBUF
            OPEN( XST_LUN, FILE='diag_nc/x_state.bin', STATUS='old',    &
                  ACCESS='direct', FORM='unformatted',                 &
                  RECL=RECL, IOSTAT=IOS )

            IF ( IOS .EQ. 0 ) THEN

               READ( XST_LUN, REC=1, IOSTAT=IOS ) XBUF

               IF ( IOS .EQ. 0 ) THEN

                  ! Scatter in the same order as the writer (n, then j, i)
                  IDX = 0
                  DO N = 1, NNEMS
                  DO J = 1, JJPAR
                  DO I = 1, IIPAR
                     IDX = IDX + 1
                     EMS_SF(I,J,1,N) = XBUF(IDX)
                  ENDDO
                  ENDDO
                  ENDDO

                  ! M > 1 (MMSCL=1 in practice): set to log(default)
                  IF ( MMSCL .GT. 1 ) THEN
                     DO N = 1, NNEMS
                     DO M = 2, MMSCL
                     DO J = 1, JJPAR
                     DO I = 1, IIPAR
                        EMS_SF(I,J,M,N) = LOG( EMS_SF_DEFAULT(N) )
                     ENDDO
                     ENDDO
                     ENDDO
                     ENDDO
                  ENDIF

                  CLOSE( XST_LUN )
                  DEALLOCATE( XBUF )
                  RETURN

               ENDIF
               CLOSE( XST_LUN )
            ENDIF
            DEALLOCATE( XBUF )
         ENDIF
      ENDIF

      ! Fallback: log-space default scaling factors everywhere
      ! (G4 / FD / reference run, or missing / unreadable x_state.bin)
      DO N = 1, NNEMS
      DO M = 1, MMSCL
      DO J = 1, JJPAR
      DO I = 1, IIPAR
         EMS_SF(I,J,M,N) = LOG( EMS_SF_DEFAULT(N) )
      ENDDO
      ENDDO
      ENDDO
      ENDDO

      END SUBROUTINE READ_STATE_BIN

      END MODULE STATE_IO_MOD
