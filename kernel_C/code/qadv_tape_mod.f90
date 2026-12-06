! $Id: qadv_tape_mod.f90 $
!------------------------------------------------------------------------------
!                  Harvard University Atmospheric Chemistry Modeling Group    !
!------------------------------------------------------------------------------
!BOP
!
! !MODULE: Qadv_Tape_Mod
!
! !DESCRIPTION: Forward tape for the TPCORE FVDAS adjoint.
!
!  The true discrete adjoint of Fzppm needs the FORWARD pre-transport tracer
!  (q_adv = the tracer after the horizontal advective-form update [E], which
!  Fzppm reads) in order to FREEZE the nonlinear PPM slope-limiter branches
!  during the reverse pass.  q_adv is an intermediate of the 5-min dynamics
!  sub-step and is NOT checkpointed anywhere else, so we record it here.
!
!  This tape is a DIRECT-ACCESS UNFORMATTED file.  One record per 5-min
!  dynamics sub-step, containing TWO tracers back-to-back:
!       record k = [ q(:,:,:,44) , q(:,:,:,45) ]      (CO2, CO2ff)
!  Record length = 2 * IM * JM * KM * 8 bytes (two REAL*8 fields).
!
!  Usage:
!    FORWARD PASS (write):
!       CALL Qadv_Tape_Open_Write( IM, JM, KM )   ! once, in Init_Tpcore
!       CALL Qadv_Tape_Write( q(:,:,:,44), q(:,:,:,45) )  ! each Tpcore_FvDas call
!       CALL Qadv_Tape_Close()                    ! once, in Exit_Tpcore
!    ADJOINT PASS (read, records traversed in reverse):
!       CALL Qadv_Tape_Open_Read( IM, JM, KM )    ! once, in Init_Tpcore_Adj
!       CALL Qadv_Tape_Read( q44, q45 )           ! each Tpcore_FvDas_Adj call
!       CALL Qadv_Tape_Close()                    ! once, in Exit_Tpcore_Adj
!
!  The record counter qadv_step is SAVE: it counts 1..N during the forward
!  pass and N..1 during the adjoint pass.  The number of records N is
!  recovered in Open_Read from the file size, so a SEPARATE forward run
!  (different process) is also supported.
!
!  CO2 tracer index = 44, CO2ff tracer index = 45 (configurable below).
!
! !INTERFACE:
!
MODULE Qadv_Tape_Mod
!
! !USES:
!
  IMPLICIT NONE
  PRIVATE
  SAVE
!
! !PUBLIC MEMBER FUNCTIONS:
!
  PUBLIC :: Qadv_Tape_Open_Write
  PUBLIC :: Qadv_Tape_Open_Read
  PUBLIC :: Qadv_Tape_Write
  PUBLIC :: Qadv_Tape_Read
  PUBLIC :: Qadv_Tape_Close
!
! !PRIVATE DATA MEMBERS:
!
  ! Record counter (forward: 1..N, adjoint: N..1).
  INTEGER :: qadv_step = 0

  ! Unit number and record length (in file storage units = bytes for
  ! unformatted direct access).
  INTEGER, PARAMETER :: lun = 785
  INTEGER :: recl_bytes = 0
  LOGICAL :: file_open = .false.

  ! Tape file name (created in the run directory).
  CHARACTER(LEN=255), PARAMETER :: fname = 'qadv_tape.bin'

CONTAINS

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Qadv_Tape_Open_Write
!
! !DESCRIPTION: Opens the tape for WRITING (forward pass).  Truncates any
!  existing file and resets the record counter.
!
  SUBROUTINE Qadv_Tape_Open_Write( IM, JM, KM )
    INTEGER, INTENT(IN) :: IM, JM, KM
    REAL*8  :: qd1(IM,JM,KM), qd2(IM,JM,KM)

    ! Close any lingering open (e.g. a previous read-mode open).
    IF ( file_open ) CLOSE( UNIT=lun )

    ! Record length = two tracer fields of IM*JM*KM REAL*8.
    INQUIRE( IOLENGTH=recl_bytes ) qd1, qd2
    OPEN( UNIT=lun, FILE=fname, STATUS='replace', ACCESS='direct', &
          FORM='unformatted', RECL=recl_bytes )

    file_open = .true.
    qadv_step = 0
  END SUBROUTINE Qadv_Tape_Open_Write
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Qadv_Tape_Open_Read
!
! !DESCRIPTION: Opens the tape for READING (adjoint pass).  Recovers the
!  number of records N from the file size and starts reading from the LAST
!  record (N), decrementing.
!
  SUBROUTINE Qadv_Tape_Open_Read( IM, JM, KM )
    INTEGER, INTENT(IN) :: IM, JM, KM
    REAL*8  :: qd1(IM,JM,KM), qd2(IM,JM,KM)
    INTEGER :: fsize

    IF ( file_open ) CLOSE( UNIT=lun )

    INQUIRE( IOLENGTH=recl_bytes ) qd1, qd2
    OPEN( UNIT=lun, FILE=fname, STATUS='old', ACCESS='direct', &
          FORM='unformatted', RECL=recl_bytes )

    file_open = .true.

    ! Recover the number of records N.  Prefer the SAVE counter (forward
    ! pass already ran in THIS process, so qadv_step == N).  Only fall back
    ! to the file size when qadv_step <= 0 (separate forward run), because
    ! INQUIRE(SIZE=) and INQUIRE(IOLENGTH=) may disagree on the storage-unit
    ! size (bytes vs 4-byte words) on some compilers.
    IF ( qadv_step <= 0 ) THEN
       INQUIRE( UNIT=lun, SIZE=fsize )
       qadv_step = fsize / recl_bytes
    END IF
  END SUBROUTINE Qadv_Tape_Open_Read
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Qadv_Tape_Write
!
! !DESCRIPTION: Writes one record (the two tracer fields) and increments the
!  record counter.
!
  SUBROUTINE Qadv_Tape_Write( q44, q45 )
    REAL*8, INTENT(IN) :: q44(:,:,:), q45(:,:,:)
    qadv_step = qadv_step + 1
    WRITE( UNIT=lun, REC=qadv_step ) q44, q45
  END SUBROUTINE Qadv_Tape_Write
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Qadv_Tape_Read
!
! !DESCRIPTION: Reads the current record (the two tracer fields) and
!  decrements the record counter.
!
  SUBROUTINE Qadv_Tape_Read( q44, q45 )
    REAL*8, INTENT(OUT) :: q44(:,:,:), q45(:,:,:)
    READ( UNIT=lun, REC=qadv_step ) q44, q45
    qadv_step = qadv_step - 1
  END SUBROUTINE Qadv_Tape_Read
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Qadv_Tape_Close
!
! !DESCRIPTION: Closes the tape (if open).
!
  SUBROUTINE Qadv_Tape_Close()
    IF ( file_open ) CLOSE( UNIT=lun )
    file_open = .false.
  END SUBROUTINE Qadv_Tape_Close
!EOC

END MODULE Qadv_Tape_Mod
