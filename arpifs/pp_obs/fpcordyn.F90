SUBROUTINE FPCORDYN(KFIELDS,KGPST,KGPEND,PROW,KFLDROW,KFPROMA,LD3D,KFPCOD)


#include "tsmbkind.h"

USE YOMAFN   , ONLY : TFP_HU     ,TFP_SP     ,TFP_PJET   ,TFP_LNSP   ,TFP_O3MX
USE YOMFPC   , ONLY : LFPLOSP  ,LFPRH100
USE YOMDYN   , ONLY : NLOSP

#ifdef DOC

!**** *FPCORDYN*  - FULL-POS corrector for dynamic fields after 
!                   horizontal interpolations

!     PURPOSE.
!     --------
!        To correct dynamic fields after the horizontal interpolations that 
!        may create overshoots, or to recover the requested fields.

!**   INTERFACE.
!     ----------
!       *CALL* *FPCORDYN*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KFIELDS  : number of fields to treat
!         KGPST    : first output point in row.
!         KGPEND   : last output point in row.
!         KFLDROW  : number of fields in row.
!         KFPROMA  : length of the output row.
!         LD3D     : .TRUE. if the field is 3D ; else 2D
!         KFPCOD   : internal code number of fields
!        INPUT/OUTPUT:
!         PROW     : fields rows to correct.

!        IMPLICIT ARGUMENTS
!        --------------------
!          See #include below. 

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls FPHOR12.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-09-02 from FPINTDYN
!    R. El Khatib : 99-10-25 More flexibility for Ps/Log(Ps), LFPRH100
!    R. El Khatib : 99-12-02 Control of O3
!    R. El Khatib : 00-08-18 derived types
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M, INTENT(IN) :: KFIELDS, KGPST, KGPEND
INTEGER_M, INTENT(IN) :: KFLDROW, KFPROMA
LOGICAL, INTENT(IN)   :: LD3D(KFIELDS)
INTEGER_M, INTENT(IN) :: KFPCOD(KFLDROW)

REAL_B,    INTENT(INOUT) :: PROW(KFPROMA,KFLDROW)

REAL_B :: ZDUM(KFPROMA), ZMIN(KFPROMA), ZMAX(KFPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICOR, JFLD, JI


!     ------------------------------------------------------------------

DO JFLD=1,KFIELDS

  IF (LD3D(JFLD)) THEN
    IF (KFPCOD(JFLD) == TFP_HU%ICOD) THEN
      ZMIN(KGPST:KGPEND)=_ZERO_
      IF (LFPRH100) THEN
!       0. < Relative moisture < 100.
        ZMAX(KGPST:KGPEND)=100.0_JPRB
      ELSE
!       0. < Relative moisture < 1.
        ZMAX(KGPST:KGPEND)=_ONE_
      ENDIF 
      ICOR=6
    ELSEIF (KFPCOD(JFLD) == TFP_O3MX%ICOD) THEN
!     Ozone > 0.
      ZMIN(KGPST:KGPEND)=_ZERO_
      ICOR=4
    ELSE
      ICOR=0
    ENDIF
  ELSE
    IF (KFPCOD(JFLD) == TFP_SP%ICOD) THEN
!     After interpolation of log(Ps) for better consistency with PHIs,
!     Recover Ps or keep Log(Ps) : 
      IF (.NOT.LFPLOSP .OR. NLOSP == 1) THEN
        DO JI=KGPST,KGPEND
          PROW(JI,JFLD)=EXP(PROW(JI,JFLD))
        ENDDO
      ENDIF
      ICOR=0
    ELSEIF(KFPCOD(JFLD) == TFP_LNSP%ICOD) THEN
!     After interpolation of log(Ps) for better consistency with PHIs,
!     Keep Log(Ps) or recover Ps :
      IF (.NOT.LFPLOSP .AND. NLOSP == 1) THEN
        DO JI=KGPST,KGPEND
          PROW(JI,JFLD)=EXP(PROW(JI,JFLD))
        ENDDO
      ENDIF
      ICOR=0
    ELSEIF(KFPCOD(JFLD) == TFP_PJET%ICOD) THEN
!           Jet pressure > 0.
      ZMIN(KGPST:KGPEND)=_ZERO_
      ICOR=4
    ELSE
      ICOR=0
    ENDIF
  ENDIF

  IF (ICOR /= 0) THEN
    CALL FPHOR12(JFLD,KGPST,KGPEND,PROW,KFLDROW,KFPROMA,ICOR,ZDUM,&
     &ZDUM,ZMIN,ZMAX,ZDUM,ZDUM)
  ENDIF

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPCORDYN
