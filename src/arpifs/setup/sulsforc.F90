SUBROUTINE SULSFORC(KULOUT)

!**** *SULSFORC*   - Initialize forcing parameters

!     Purpose.
!     --------
!           Initialize YOMLSFORC and checkings

!**   Interface.
!     ----------
!        *CALL* *SULSFORC(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation academic case and 1D model (SCUM)

!     Author.
!     -------
!        S. Malardel

!     Modifications.
!     --------------
!        Original : 06-01-04

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULNAM, NULOUT,NULERR
USE YOM_YGFL  ,ONLY : NGFL_FORC
USE YOMCT0    ,ONLY : NSTOP
USE YOMDYN    ,ONLY : TSTEP

USE YOMLSFORC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)   :: KULOUT ! logical unit of output file

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ITOT_FORC, IFORCECH
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

#include "posnam.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------

#include "namlsforc.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SULSFORC',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!         1. Set implicit default values for YOMLSFORC

LGEOST_UV_FRC = .FALSE.
RCORIO_FORC = 0._JPRB
RZ0_FORC = 0._JPRB
NL_GEOST_UV_TIME(:) =999
NGEOST_UV_FREQ = 999
NGEOST_U_DEB = 1
NGEOST_U_NUM = 0
NGEOST_V_DEB = 1
NGEOST_V_NUM = 0

LUV_ADV_FRC = .FALSE.
NL_UV_ADV_TIME(:) = 999
NUV_ADV_FREQ = 999
NU_ADV_DEB = 1
NU_ADV_NUM = 0
NV_ADV_DEB = 1
NV_ADV_NUM = 0

LT_ADV_FRC = .FALSE.
NL_T_ADV_TIME(:) = 999
NT_ADV_FREQ = 999
NT_ADV_DEB = 1
NT_ADV_NUM = 0

LQV_ADV_FRC = .FALSE.
NL_QV_ADV_TIME(:) = 999
NQV_ADV_FREQ = 999
NQV_ADV_DEB = 1
NQV_ADV_NUM = 0

LSW_FRC = .FALSE.
NL_LSW_TIME(:) = 999
NLSW_FREQ = 999
NLSW_DEB = 1
NLSW_NUM = 0

LSOMEGA_FRC = .FALSE.
NL_LSOMEGA_TIME(:) = 999
NLSOMEGA_FREQ = 999
NLSOMEGA_DEB = 1
NLSOMEGA_NUM = 0

!  Surface forcing
NSH_FORC_DEB = 1
NSH_FORC_NUM = 0
NLH_FORC_DEB = 1
NLH_FORC_NUM = 0

!         2. Read namelist for forcing

CALL POSNAM(NULNAM,'NAMLSFORC')
READ (NULNAM,NAMLSFORC)


WRITE(NULOUT,*) 'NL_T_ADV_TIME(1) = ',NL_T_ADV_TIME(1)
WRITE(NULOUT,*) 'NL_T_ADV_TIME(2) = ',NL_T_ADV_TIME(2)
WRITE(NULOUT,*) 'NL_T_ADV_TIME(3) = ',NL_T_ADV_TIME(3)
WRITE(NULOUT,*) 'NL_T_ADV_TIME(4) = ',NL_T_ADV_TIME(4)
WRITE(NULOUT,*) 'NL_T_ADV_TIME(5) = ',NL_T_ADV_TIME(5)
WRITE(NULOUT,*) 'NL_T_ADV_TIME(6) = ',NL_T_ADV_TIME(6)

WRITE(NULOUT,*) 'NL_QV_ADV_TIME(1) = ',NL_QV_ADV_TIME(1)
WRITE(NULOUT,*) 'NL_QV_ADV_TIME(2) = ',NL_QV_ADV_TIME(2)
WRITE(NULOUT,*) 'NL_QV_ADV_TIME(3) = ',NL_QV_ADV_TIME(3)
WRITE(NULOUT,*) 'NL_QV_ADV_TIME(4) = ',NL_QV_ADV_TIME(4)
WRITE(NULOUT,*) 'NL_QV_ADV_TIME(5) = ',NL_QV_ADV_TIME(5)
WRITE(NULOUT,*) 'NL_QV_ADV_TIME(6) = ',NL_QV_ADV_TIME(6)



!CALL TEST_NAM_SUB

!         3. Check namelist values

ITOT_FORC = NGEOST_U_NUM + NGEOST_V_NUM &
                         + NU_ADV_NUM + NV_ADV_NUM + NT_ADV_NUM + NQV_ADV_NUM &
                         + MAX(NLSW_NUM,NLSOMEGA_NUM)
IF (ITOT_FORC > NGFL_FORC) CALL ABOR1('Size of NGFL_FORC too small')

IF (LSW_FRC .AND. LSOMEGA_FRC) THEN
CALL ABOR1('You can not have a large scale vertical advection prescibed both in w and omega')
ENDIF

IFORCECH= NGEOST_UV_FREQ*(NGEOST_U_NUM-1)
IF ( (NGEOST_UV_FREQ/=999) .AND. (IFORCECH/=(NSTOP*INT(TSTEP))) ) THEN
  CALL ABOR1('NGEOST_UV_FREQ is not an exact fraction of the the total simulation time')
ENDIF
IF ( (NGEOST_UV_FREQ/=999) .AND.(NL_GEOST_UV_TIME(1)/=999) ) THEN
  CALL ABOR1('NGEOST_UV : You can not prescribe both a frequency and a time table for the forcing')
ENDIF

IFORCECH= NUV_ADV_FREQ*(NU_ADV_NUM-1)
IF ( (NUV_ADV_FREQ/=999 ) .AND. (IFORCECH/=(NSTOP*INT(TSTEP))) ) THEN
  CALL ABOR1('NUV_ADV_FREQ is not an exact fraction of the the total simulation time')
ENDIF
IF ( (NUV_ADV_FREQ/=999 ) .AND. (NL_UV_ADV_TIME(1)/=999 ) ) THEN
  CALL ABOR1(' NUV_ADV: You can not prescribe both a frequency and a time table for the forcing')
ENDIF

IFORCECH= NT_ADV_FREQ*(NT_ADV_NUM-1)
IF ( (NT_ADV_FREQ/=999 ) .AND. (IFORCECH/=(NSTOP*INT(TSTEP))) ) THEN
  CALL ABOR1('NT_ADV_FREQ is not an exact fraction of the the total simulation time')
ENDIF
IF ( (NT_ADV_FREQ/=999 ) .AND. (NL_T_ADV_TIME(1)/=999 ) ) THEN
  CALL ABOR1(' NT_ADV: You can not prescribe both a frequency and a time table for the forcing')
ENDIF

IFORCECH= NQV_ADV_FREQ*(NQV_ADV_NUM-1)
IF ( (NQV_ADV_FREQ/=999 ) .AND. (IFORCECH/=(NSTOP*INT(TSTEP))) ) THEN
  CALL ABOR1('NQV_ADV_FREQ is not an exact fraction of the the total simulation time')
ENDIF
IF ( (NQV_ADV_FREQ/=999 ) .AND. (NL_QV_ADV_TIME(1)/=999 ) ) THEN
  CALL ABOR1(' NQV_ADV: You can not prescribe both a frequency and a time table for the forcing')
ENDIF

IFORCECH= NLSW_FREQ*(NLSW_NUM-1)
IF ( (NLSW_FREQ/=999 ) .AND. (IFORCECH/=(NSTOP*INT(TSTEP))) ) THEN
  CALL ABOR1('NLSW_FREQ is not an exact fraction of the the total simulation time')
ENDIF
IF ( (NLSW_FREQ/=999 ) .AND. (NL_LSW_TIME(1)/=999 ) ) THEN
  CALL ABOR1(' NLSW: You can not prescribe both a frequency and a time table for the forcing')
ENDIF

IFORCECH= NLSOMEGA_FREQ*(NLSOMEGA_NUM-1)
IF ( (NLSOMEGA_FREQ/=999 ) .AND. (IFORCECH/=(NSTOP*INT(TSTEP))) ) THEN
  CALL ABOR1('NLSOMEGA_FREQ is not an exact fraction of the the total simulation time')
ENDIF
IF ( (NLSOMEGA_FREQ/=999 ) .AND. (NL_LSOMEGA_TIME(1)/=999 ) ) THEN
  CALL ABOR1(' NLSOMEGA: You can not prescribe both a frequency and a time table for the forcing')
ENDIF

!         4. Transfert local namelist array NL_xxx_TIME to module array  Nxxx_TIME

IF ( NL_GEOST_UV_TIME(1)/=999 ) THEN
ALLOCATE(NGEOST_UV_TIME(NGEOST_U_NUM))
NGEOST_UV_TIME(1:NGEOST_U_NUM)=NL_GEOST_UV_TIME(1:NGEOST_U_NUM)
ENDIF

IF (NL_UV_ADV_TIME(1)/=999 ) THEN
ALLOCATE(NUV_ADV_TIME(NU_ADV_NUM))
NUV_ADV_TIME(1:NU_ADV_NUM)=NL_UV_ADV_TIME(1:NU_ADV_NUM)
ENDIF

IF (NL_T_ADV_TIME(1)/=999 ) THEN
ALLOCATE(NT_ADV_TIME(NT_ADV_NUM))
NT_ADV_TIME(1:NT_ADV_NUM)=NL_T_ADV_TIME(1:NT_ADV_NUM)
ENDIF

IF (NL_QV_ADV_TIME(1)/=999 ) THEN
ALLOCATE(NQV_ADV_TIME(NQV_ADV_NUM))
NQV_ADV_TIME(1:NQV_ADV_NUM)=NL_QV_ADV_TIME(1:NQV_ADV_NUM)
ENDIF

IF (NL_LSW_TIME(1)/=999 ) THEN
ALLOCATE(NLSW_TIME(NLSW_NUM))
NLSW_TIME(1:NLSW_NUM)=NL_LSW_TIME(1:NLSW_NUM)
ENDIF

IF (NL_LSOMEGA_TIME(1)/=999 ) THEN
ALLOCATE(NLSOMEGA_TIME(NLSOMEGA_NUM))
NLSOMEGA_TIME(1:NLSOMEGA_NUM)=NL_LSOMEGA_TIME(1:NLSW_NUM)
ENDIF

! Surface ...

IF (NL_SH_ADV_TIME(1)/=999 ) THEN
ALLOCATE(NT_SH_ADV_TIME(NSH_FORC_NUM))
NT_SH_ADV_TIME(1:NSH_FORC_NUM)=NL_SH_ADV_TIME(1:NSH_FORC_NUM)
ENDIF

IF (NL_LH_ADV_TIME(1)/=999 ) THEN
ALLOCATE(NT_LH_ADV_TIME(NLH_FORC_NUM))
NT_LH_ADV_TIME(1:NLH_FORC_NUM)=NL_LH_ADV_TIME(1:NLH_FORC_NUM)
ENDIF


!         5. Check print

WRITE(UNIT=KULOUT,FMT='('' LGEOST_UV_FRC = '',L5,''RCORIO_FORC = '',E6.4           &
 & '' NGEOST_UV_FREQ = '',I5,'' NGEOST_UV_DEB = '',I3,'' NGEOST_UV_NUM = '',I3 )') &
 & LGEOST_UV_FRC, RCORIO_FORC, NGEOST_UV_FREQ, NGEOST_U_DEB, NGEOST_U_NUM

WRITE(UNIT=KULOUT,FMT='(''  LUV_ADV_FRC = '',L5,                           &
 & '' NUV_ADV_FREQ = '',I5,'' NU_ADV_DEB = '',I3,'' NU_ADV_NUM = '',I3, &
 & '' NV_ADV_DEB = '',I3,'' NV_ADV_NUM = '',I3 )') &
 & LUV_ADV_FRC, NUV_ADV_FREQ, NU_ADV_DEB, NU_ADV_NUM, NV_ADV_DEB, NV_ADV_NUM

WRITE(UNIT=KULOUT,FMT='(''  LT_ADV_FRC = '',L5,                           &
 & '' NT_ADV_FREQ = '',I5,'' NT_ADV_DEB = '',I3,'' NT_ADV_NUM = '',I3 )') &
 & LT_ADV_FRC, NT_ADV_FREQ, NT_ADV_DEB, NT_ADV_NUM

WRITE(UNIT=KULOUT,FMT='(''  LQV_ADV_FRC = '',L5,                           &
 & '' NQV_ADV_FREQ = '',I5,'' NQV_ADV_DEB = '',I3,'' NQV_ADV_NUM = '',I3 )') &
 & LQV_ADV_FRC, NQV_ADV_FREQ, NQV_ADV_DEB, NQV_ADV_NUM

WRITE(UNIT=KULOUT,FMT='(''  LSW_FRC = '',L5,                           &
 & '' NLSW_FREQ = '',I5,'' NLSW_DEB = '',I3,'' NLSW_NUM = '',I3 )') &
 & LSW_FRC, NLSW_FREQ, NLSW_DEB, NLSW_NUM

WRITE(UNIT=KULOUT,FMT='(''  LSOMEGA_FRC = '',L5,                           &
 & '' NLSOMEGA_FREQ = '',I5,'' NLSOMEGA_DEB = '',I3,'' NLSOMEGA_NUM = '',I3 )') &
 & LSOMEGA_FRC, NLSOMEGA_FREQ, NLSOMEGA_DEB, NLSOMEGA_NUM

! -----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SULSFORC',1,ZHOOK_HANDLE)
END SUBROUTINE SULSFORC
