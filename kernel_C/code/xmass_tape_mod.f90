! $Id: xmass_tape_mod.f90 $
!------------------------------------------------------------------------------
!                  Harvard University Atmospheric Chemistry Modeling Group    !
!------------------------------------------------------------------------------
!BOP
!
! !MODULE: Xmass_Tape_Mod
!
! !DESCRIPTION: Forward tape for the TPCORE FVDAS adjoint mass fluxes.
!
!  The forward transport (GEOS4_GEOS5_GLOBAL_ADV) computes the horizontal
!  pressure-fixer mass fluxes XMASS/YMASS via DO_PJC_PFIX.  The adjoint
!  transport (GEOS4_GEOS5_GLOBAL_ADV_ADJ) was re-computing them with
!  DO_PJC_PFIX, but the recomputed fluxes differ ~2.3x from the forward ones
!  (because P_TP1/P_TP2 / delpm / A3 winds are read at the adjoint time,
!  which does not match the forward time).  This tape bypasses the recompute:
!  the forward pass records XMASS/YMASS and the adjoint pass reads them back.
!
!  This tape is a DIRECT-ACCESS UNFORMATTED file.  One record per transport
!  step, containing TWO 3-D fields back-to-back:
!       record k = [ XMASS(1:IM,1:JM,1:KM) , YMASS(1:IM,1:JM,1:KM) ]
!  Record length = 2 * IM * JM * KM * 8 bytes (two REAL*8 fields).
!  XMASS/YMASS are the DO_PJC_PFIX output arrays, stored in their NATIVE
!  bottom-up orientation (NOT flipped); the adjoint still applies
!  XMASS(:,:,LLPAR:1:-1) at the TPCORE_FVDAS_ADJ call, exactly as before.
!
!  Usage:
!    FORWARD PASS (write):
!       CALL Xmass_Tape_Open_Write( IM, JM, KM )   ! once, in INIT_TRANSPORT
!       CALL Xmass_Tape_Write( XMASS, YMASS )      ! each GEOS4_GEOS5_GLOBAL_ADV
!       CALL Xmass_Tape_Close()                    ! once, in CLEANUP_TRANSPORT
!    ADJOINT PASS (read, records traversed in reverse):
!       CALL Xmass_Tape_Open_Read( IM, JM, KM )    ! once, in INIT_TRANSPORT
!       CALL Xmass_Tape_Read( XMASS, YMASS )       ! each GEOS4_GEOS5_GLOBAL_ADV_ADJ
!       CALL Xmass_Tape_Close()                    ! once, in CLEANUP_TRANSPORT
!
!  The record counter xmass_step is SAVE: it counts 1..N during the forward
!  pass and N..1 during the adjoint pass.  The number of records N is
!  recovered in Open_Read from the file size, so a SEPARATE forward run
!  (different process) is also supported.  Forward and adjoint run in the
!  SAME GEOS-Chem executable, so the SAVE counter is preserved between the
!  two passes.
!
! !INTERFACE:
!
MODULE Xmass_Tape_Mod
!
! !USES:
!
  IMPLICIT NONE
  PRIVATE
  SAVE
!
! !PUBLIC MEMBER FUNCTIONS:
!
  PUBLIC :: Xmass_Tape_Open_Write
  PUBLIC :: Xmass_Tape_Open_Read
  PUBLIC :: Xmass_Tape_Write
  PUBLIC :: Xmass_Tape_Read
  PUBLIC :: Xmass_Tape_Close
!
! !PRIVATE DATA MEMBERS:
!
  ! Record counter (forward: 1..N, adjoint: N..1).
  INTEGER :: xmass_step = 0

  ! Unit number and record length (in file storage units = bytes for
  ! unformatted direct access).
  INTEGER, PARAMETER :: lun = 786
  INTEGER :: recl_bytes = 0
  LOGICAL :: file_open = .false.

  ! Tape file name (created in the run directory).
  CHARACTER(LEN=255), PARAMETER :: fname = 'xmass_tape.bin'

CONTAINS

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Xmass_Tape_Open_Write
!
! !DESCRIPTION: Opens the tape for WRITING (forward pass).  Truncates any
!  existing file and resets the record counter.
!
  SUBROUTINE Xmass_Tape_Open_Write( IM, JM, KM )
    INTEGER, INTENT(IN) :: IM, JM, KM
    REAL*8  :: xd1(IM,JM,KM), xd2(IM,JM,KM)

    ! Close any lingering open (e.g. a previous read-mode open).
    IF ( file_open ) CLOSE( UNIT=lun )

    ! Record length = two mass-flux fields of IM*JM*KM REAL*8.
    INQUIRE( IOLENGTH=recl_bytes ) xd1, xd2
    OPEN( UNIT=lun, FILE=fname, STATUS='replace', ACCESS='direct', &
          FORM='unformatted', RECL=recl_bytes )

    file_open = .true.
    xmass_step = 0
  END SUBROUTINE Xmass_Tape_Open_Write
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Xmass_Tape_Open_Read
!
! !DESCRIPTION: Opens the tape for READING (adjoint pass).  Recovers the
!  number of records N from the file size and starts reading from the LAST
!  record (N), decrementing.
!
  SUBROUTINE Xmass_Tape_Open_Read( IM, JM, KM )
    INTEGER, INTENT(IN) :: IM, JM, KM
    REAL*8  :: xd1(IM,JM,KM), xd2(IM,JM,KM)
    INTEGER :: fsize

    IF ( file_open ) CLOSE( UNIT=lun )

    INQUIRE( IOLENGTH=recl_bytes ) xd1, xd2
    OPEN( UNIT=lun, FILE=fname, STATUS='old', ACCESS='direct', &
          FORM='unformatted', RECL=recl_bytes )

    file_open = .true.

    ! Recover the number of records N.  Prefer the SAVE counter (forward
    ! pass already ran in THIS process, so xmass_step == N).  Only fall back
    ! to the file size when xmass_step <= 0 (separate forward run), because
    ! INQUIRE(SIZE=) and INQUIRE(IOLENGTH=) may disagree on the storage-unit
    ! size (bytes vs 4-byte words) on some compilers.
    IF ( xmass_step <= 0 ) THEN
       INQUIRE( UNIT=lun, SIZE=fsize )
       xmass_step = fsize / recl_bytes
    END IF
  END SUBROUTINE Xmass_Tape_Open_Read
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Xmass_Tape_Write
!
! !DESCRIPTION: Writes one record (the two mass-flux fields) and increments
!  the record counter.
!
  SUBROUTINE Xmass_Tape_Write( XMASS, YMASS )
    REAL*8, INTENT(IN) :: XMASS(:,:,:), YMASS(:,:,:)
    xmass_step = xmass_step + 1
    WRITE( UNIT=lun, REC=xmass_step ) XMASS, YMASS
  END SUBROUTINE Xmass_Tape_Write
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Xmass_Tape_Read
!
! !DESCRIPTION: Reads the current record (the two mass-flux fields) and
!  decrements the record counter.
!
  SUBROUTINE Xmass_Tape_Read( XMASS, YMASS )
    REAL*8, INTENT(OUT) :: XMASS(:,:,:), YMASS(:,:,:)
    READ( UNIT=lun, REC=xmass_step ) XMASS, YMASS
    xmass_step = xmass_step - 1
  END SUBROUTINE Xmass_Tape_Read
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Xmass_Tape_Close
!
! !DESCRIPTION: Closes the tape (if open).
!
  SUBROUTINE Xmass_Tape_Close()
    IF ( file_open ) CLOSE( UNIT=lun )
    file_open = .false.
  END SUBROUTINE Xmass_Tape_Close
!EOC

END MODULE Xmass_Tape_Mod
