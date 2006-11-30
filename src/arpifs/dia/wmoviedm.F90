SUBROUTINE WMOVIEDM (CDCOMM,KLEV,PFPDAT,KPARAM,KTYP)

!**** *WMOVIEDM* -

!     Purpose.
!     --------
!     Movies

!**   Interface.
!     ----------
!        *CALL* *WMOVIEDM(CDCOMM,KLEV,PFPDAT,KPARAM,KTYP)

!        Explicit arguments :     PFPDAT - Spectral array
!        --------------------

!     Method.
!     -------
!        See documentation

!     Author.
!     -------
!        Pascal Lamboley *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 92-06-02
!        Modified : 95-12-22 M.Hamrud    Change of ZWRK layout
!        Modified : 97-08-06 P. Lamboley format 4.2
!        Modified : 97-12-15 D. Giard call to espeeresm
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of argument .FALSE. in 'CALL SPEREE'.
!         - removal of the last argument (.TRUE.) in 'CALL DIWRGRID'.
!        Phasing  :  98-12-13 M. Zitouni:Removed LMESSP,NSTAGP,NLOENG because
!                                        they were not used.
!    R. El Khatib : 99-12-28 remove poles rows
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPIS
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
USE YOMDIM   , ONLY :     NSPEC2   
USE YOMPPC   , ONLY : MPLEV
USE YOMDYN   , ONLY : TSTEP
USE YOMCT3   , ONLY : NSTEP
USE YOMGEM   , ONLY : NGPTOTG  ,NGPTOT
USE YOMMP    , ONLY : MYPROC
USE YOMOP    , ONLY : MAXFIELD ,NAGDIO

IMPLICIT NONE

CHARACTER         ,INTENT(IN)    :: CDCOMM*(*) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
REAL(KIND=JPRB)                  :: PFPDAT(NSPEC2) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KPARAM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYP 
INTEGER(KIND=JPIM) ::ISEC
REAL(KIND=JPRB) :: ZWRK(NGPTOT)
REAL(KIND=JPRB) :: ZTIME
INTEGER(KIND=JPIS) :: ISHORT(NGPTOTG)
INTEGER(KIND=JPIM) :: IBITS,ICOMPRESS
CHARACTER (LEN = 30),POINTER :: CLCOMM(:)
REAL(KIND=JPRB),POINTER :: ZWRKG(:,:)
INTEGER(KIND=JPIM),POINTER :: I_KGLEV(:)
SAVE I_KGLEV,ZWRKG,CLCOMM

INTEGER(KIND=JPIM) :: IFLD, IOPROC, IROF, J, JLEV

LOGICAL :: LLOPEN

REAL(KIND=JPRB) :: ZEPS, ZMAX, ZMIN, ZRA, ZRB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "diwrgrid.intfb.h"
#include "speree.intfb.h"
#include "wmovieh.intfb.h"
#include "wrimoph.intfb.h"

IF (LHOOK) CALL DR_HOOK('WMOVIEDM',0,ZHOOK_HANDLE)
IF (.NOT.ASSOCIATED(ZWRKG)) ALLOCATE (ZWRKG(NGPTOTG,MAXFIELD))
IF (.NOT.ASSOCIATED(I_KGLEV)) ALLOCATE (I_KGLEV(MAXFIELD))
IF (.NOT.ASSOCIATED(CLCOMM)) ALLOCATE (CLCOMM(MAXFIELD))

IF (KTYP == 1) THEN
  DO IFLD=1,KPARAM
    IOPROC=NAGDIO(1,IFLD)
    IF (MYPROC <= IOPROC) THEN
      INQUIRE (NPPPSH,OPENED=LLOPEN)
      IF (.NOT.LLOPEN) CALL WMOVIEH
!     Write out comments
      ISEC=NSTEP*TSTEP
      ZTIME=REAL(NSTEP,JPRB)*TSTEP/3600._JPRB
      IF (I_KGLEV(IFLD) >= 0) THEN
        WRITE (NULOUT,100) CLCOMM(IFLD),ZTIME,ISEC,&
         & I_KGLEV(IFLD),MPLEV(I_KGLEV(IFLD))  
      ELSE
!        KLEV=-1 : SEA PRESSURE (NO LEVEL !)
        WRITE (NULOUT,100) CLCOMM(IFLD),ZTIME,ISEC
      ENDIF
    ENDIF
  ENDDO
ELSE
  CLCOMM(KPARAM)=CDCOMM
ENDIF

100 FORMAT ('WMOVIE : WRITING ',A,'. TIME=',F6.2,' (',I8,'s).',:,&
 & ' LEVEL ',I2,' (',I6,' Pa ).')  

ZEPS=EPSILON(1.0_JPRB)*100._JPRB
IBITS=16
ICOMPRESS=0
IF (KTYP == 0) THEN
  IOPROC=NAGDIO(1,KPARAM)
  CALL SPEREE (1,1,PFPDAT,ZWRK)
  IF (MYPROC /= IOPROC) THEN
    I_KGLEV(KPARAM)=KLEV
    CALL DIWRGRID(IOPROC,KPARAM,0,NGPTOT,ZWRK)
  ELSE
    DO J=1,NGPTOT
      ZWRKG(J,KPARAM)=ZWRK(J)
    ENDDO
  ENDIF
ELSE
  DO IFLD=1,KPARAM
    IOPROC=NAGDIO(1,IFLD)
    IF (MYPROC == IOPROC) THEN
      CALL DIWRGRID(IOPROC,KPARAM,1,NGPTOTG,ZWRKG(:,IFLD))
      ZMIN=ZWRKG(1,IFLD)
      ZMAX=ZMIN
      ZMIN=MIN(ZMIN,MINVAL(ZWRKG(1:NGPTOTG,IFLD)))
      ZMAX=MAX(ZMAX,MAXVAL(ZWRKG(1:NGPTOTG,IFLD)))
      IF (ZMAX-ZMIN < ZEPS) THEN
        ZRA=1.0_JPRB
      ELSE
        ZRA=65534._JPRB/(ZMAX-ZMIN)
      ENDIF
      ZRB=-ZRA*(ZMAX+ZMIN)*0.5_JPRB
      IROF=1
      DO IROF=1,NGPTOTG
        ISHORT(IROF)=NINT(ZRA*ZWRKG(IROF,IFLD)+ZRB)
      ENDDO
      JLEV=MPLEV(I_KGLEV(IFLD))
      CALL WRIMOPH(NSTEP,TSTEP,JLEV,CLCOMM(IFLD),IBITS,&
       & ICOMPRESS,ZRA,ZRB,ISHORT,NGPTOTG,NPPPSH)  
    ENDIF
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('WMOVIEDM',1,ZHOOK_HANDLE)
END SUBROUTINE WMOVIEDM
