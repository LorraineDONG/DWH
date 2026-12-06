!==============================================================================
! Module State_Io_Mod
!
! Reads the external-optimizer state vector x (log-space, 13 x IIPAR x JJPAR
! flattened) from diag_nc/x_state.bin and sets EMS_SF = EXP(x).  This is the
! "state read-back" mechanism for the G5 single-optimizer loop: the external
! Python L-BFGS-B driver writes x_state.bin before each geos evaluation, and
! SET_SF calls READ_STATE_BIN to apply it.  If the file is absent (or cannot
! be read), it falls back to EMS_SF_DEFAULT, preserving the G4 / FD / reference
! behaviour unchanged.
!
! File format (written by Python):
!   direct-access unformatted, ONE record of NNEMS*IIPAR*JJPAR REAL*8,
!   BIG-ENDIAN byte order (to match the ifort `-convert big_endian` build),
!   flattened order (n slowest, i fastest):
!     x[(n-1)*Ncell + (j-1)*IIPAR + (i-1)] = log( EMS_SF(i,j,1,n) )
!   with Ncell = IIPAR*JJPAR, n = 1..NNEMS, j = 1..JJPAR, i = 1..IIPAR.
!   (This is exactly the order used by the existing state.nc writer
!    DIAG_OUTPUT_WRITE_ITER, so the Python side can round-trip x.)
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
!  EMS_SF(I,J,1,N) = EXP(x).  If the file does not exist or cannot be read,
!  fall back to EMS_SF_DEFAULT for all (I,J,M,N).  (dkh 2026-11)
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

                  ! M > 1 (MMSCL=1 in practice): set to default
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

      ! Fallback: default scaling factors everywhere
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
