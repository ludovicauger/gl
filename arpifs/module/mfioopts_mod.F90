MODULE MFIOOPTS_MOD

!**** *MFIOOPTS_MOD*  - A structure holding IO options

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 11-09-2012

!     Modifications :
!     P. Marguinaud : 10-10-2013 : Remove unused options
!     P. Marguinaud : 10-10-2014 : Add LROOO (read fields in the same order as
!                                  in the input file)

USE PARKIND1, ONLY : JPRB, JPIM
USE YOMHOOK, ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

TYPE MFIOOPTS
  LOGICAL             :: LDOCP         = .FALSE. ! Compress data
  LOGICAL             :: LDOGF         = .FALSE. ! Gather fields on #1
  LOGICAL             :: LDOWR         = .FALSE. ! Write data
  LOGICAL             :: LDOW1         = .FALSE. ! #1 writes data
  LOGICAL             :: LDOWN         = .FALSE. ! All procs write to their own file (1 file/forecast term)
  LOGICAL             :: LDOCW         = .FALSE. ! All procs write to the same file
  LOGICAL             :: LUCFA         = .FALSE. ! Use C layer for writing FA files
  LOGICAL             :: LUSE_IO_SERV  = .FALSE. ! Use IO server
  LOGICAL             :: LFACPT_OPENMP = .FALSE. ! Write with FA & OpenMP
  LOGICAL             :: LFADPT_OPENMP = .FALSE. ! Read with FA & OpenMP
  LOGICAL             :: LRECV_NOORDER = .FALSE. ! MPI #1 receives messages with order
  LOGICAL             :: LFACRW        = .FALSE. ! LFI read/write in C
  INTEGER (KIND=JPIM) :: NIOROOT       = 1_JPIM  ! Number of IO roots
  INTEGER (KIND=JPIM) :: NFACTM        = 0_JPIM  ! "Facteur multiplicatif"
  LOGICAL             :: LFILN         = .FALSE. ! Files are numbered by MPI rank
  LOGICAL             :: LROOO         = .FALSE. ! Adapt to read files with fields in the wrong order
END TYPE MFIOOPTS

PRIVATE

PUBLIC :: MFIOOPTS, MFIOOPTS_GETOPTS

SAVE

CONTAINS

SUBROUTINE MFIOOPTS_GETOPTS (YDOPTS, YDIOS)

! Reckon IO options from NDISTIO and other parameters

USE YOMMP0, ONLY : NDISTIO
USE YOMIO_SERV, ONLY : IO_SERV

TYPE (MFIOOPTS), INTENT (INOUT)        :: YDOPTS
TYPE (IO_SERV),  INTENT (IN), OPTIONAL :: YDIOS

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('MFIOOPTS_MOD:MFIOOPTS_GETOPTS',0,ZHOOK_HANDLE)

IF (PRESENT (YDIOS)) THEN
  YDOPTS%LUSE_IO_SERV = YDIOS%LIO_SERV_WR
ELSE
  YDOPTS%LUSE_IO_SERV = .FALSE.
ENDIF

YDOPTS%LDOCP = (.NOT. YDOPTS%LUSE_IO_SERV) .AND. (NDISTIO(4) == 0) 
YDOPTS%LDOGF = (.NOT. YDOPTS%LUSE_IO_SERV) .AND. (NDISTIO(3) == 0) .AND. YDOPTS%LDOCP .AND. (NDISTIO(1) == 0)
YDOPTS%LDOWR = (.NOT. YDOPTS%LUSE_IO_SERV) .AND. (NDISTIO(2) == 0) .AND. YDOPTS%LDOCP .AND. (NDISTIO(1) /= 3)
YDOPTS%LDOCW = (.NOT. YDOPTS%LUSE_IO_SERV) .AND. (NDISTIO(1) == 3) .AND. YDOPTS%LDOCP

YDOPTS%LDOW1 = (.NOT. YDOPTS%LUSE_IO_SERV) .AND. (NDISTIO(1) == 0)
YDOPTS%LDOWN = (.NOT. YDOPTS%LUSE_IO_SERV) .AND. (NDISTIO(1) == 1) .OR.  YDOPTS%LDOCW
YDOPTS%LUCFA = (.NOT. YDOPTS%LUSE_IO_SERV) .AND. (NDISTIO(8) /= 0)

YDOPTS%LFACPT_OPENMP = (.NOT. YDOPTS%LUSE_IO_SERV) .AND. (NDISTIO(6) /= 0)
YDOPTS%LFADPT_OPENMP = (.NOT. YDOPTS%LUSE_IO_SERV) .AND. (NDISTIO(12) /= 0)
YDOPTS%LRECV_NOORDER = (.NOT. YDOPTS%LUSE_IO_SERV) .AND. (NDISTIO(7) /= 0)

YDOPTS%NIOROOT = MAX (NDISTIO(11), 1)
YDOPTS%LFACRW  = NDISTIO (9) /= 0
YDOPTS%NFACTM  = NDISTIO (10)

YDOPTS%LFILN = (YDOPTS%LDOWN .AND. .NOT. YDOPTS%LDOCW) .OR. (YDOPTS%NIOROOT > 1)
YDOPTS%LROOO = NDISTIO (13) /= 0


IF (LHOOK) CALL DR_HOOK ('MFIOOPTS_MOD:MFIOOPTS_GETOPTS',1,ZHOOK_HANDLE)

END SUBROUTINE MFIOOPTS_GETOPTS

END MODULE MFIOOPTS_MOD
