SUBROUTINE WRGPA(KUNIT)

!**** *WRGPA*  - Write the spectral fields to FA as grid-point 
!                   fields (Arpege or Aladin)

!     Purpose.
!     --------
!         Write the spectral fields of the model to ARPEGE ALADIN file.
!              as grid-point fields

!**   Interface.
!     ----------
!        *CALL* *WRGPA(.....)*

!        Explicit arguments :
!        --------------------
!        SPVOR etc. - spectral fields

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        ABOR1

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        Stjepan IVATEK-SAHDAN and Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!   Original : 22-06-10 from wrspeca  M. Hortal AEMET
!      D. Degrauwe  : Feb 2012 Adaptation for cy38
!      R. El Khatib : 23-Mar-2012 NIOLEVG management
!     ----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSPEC2   ,&
 & NF3D     ,NIOLEVG  
USE YOMLAP   , ONLY : NVALUE   ,RLAPIN   ,RLAPDI
USE YOMCT0   , ONLY : LNHDYN   ,LELAM    ,NPRTRV   ,NCONF 
USE YOMDYN   , ONLY : SIDELP
USE YOMMP    , ONLY : MYLEVS 
USE YOMFA    , ONLY :   YFAPSI   ,YFAKHI   ,YFAT     ,YFAPD    ,YFAVD    , &
 & YFASP    ,YFAUGEO  ,YFAVGEO  ,YFAFSP1  ,YFAFSP2  ,YFAFSP3  ,YFAFSP4  , &
 & YFAFSP5
USE YOMVAR   , ONLY : LTWGRA
USE YOMDYNA  , ONLY : LNHX
USE YOMSENS  , ONLY : LGRVOL
USE YOMGEM   , ONLY : NGPTOT   ,YRVAB
USE YOM_YGFL , ONLY : YGFL     ,YGFLC   
USE YOMSP    , ONLY : SP5SP    ,SPDIV    ,SPGFL    ,SPOR     ,SPSP     ,&
 & SPSPD    ,SPSVD    ,SPVOR    ,SPT      ,SPUB     ,&
 & SPVB  
USE YOMAFN   , ONLY : GFP_GFIS
USE YOMMCUF  , ONLY : NCUFNR   ,RMCUFFP

!      -----------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KUNIT ! logical unit for file

!      -----------------------------------------------------------

!     IFLDSPG: total number of fields to read
!     CLPREF : prefix of fields to read 
!     CLSUFF : suffix of fields to read
!     ILEVG  : global level of fields to read
!     IFLDG  : field index in global arrays
!     ZDATA  : a spectral field written to file
!     ZSPBUF : spectral buffer fields to write ; 

INTEGER(KIND=JPIM) :: IFLDSPG,   IPT,  JGFL, JSP
INTEGER(KIND=JPIM) :: JFLD, IFLDG
INTEGER(KIND=JPIM) :: I3DINI
LOGICAL   :: LLCOSP = .TRUE.
LOGICAL   :: LLFILE_TO_MODEL = .FALSE.
LOGICAL   :: LLINOR
REAL(KIND=JPRB)    ::    ZWGHT(NFLEVL)

INTEGER(KIND=JPIM),    ALLOCATABLE :: ILEVG (:), IOLEV(:)
CHARACTER (LEN = 4),  ALLOCATABLE :: CLPREF(:)
CHARACTER (LEN = 12), ALLOCATABLE :: CLSUFF(:)
REAL(KIND=JPRB) ,      ALLOCATABLE :: ZSPBUF(:,:), ZSPU(:,:), ZSPV(:,:)
REAL(KIND=JPRB) ,      ALLOCATABLE :: ZGPBUF(:,:)
REAL(KIND=JPRB) ,      ALLOCATABLE :: ZSPBUFTSP(:),ZGDSP(:),ZGD5SP(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

#include "abor1.intfb.h"
#include "ereespe.intfb.h"
#include "esperee.intfb.h"
#include "evduvgeo.intfb.h"
#include "reespe.intfb.h"
#include "speree.intfb.h"
#include "wrgp2fa.intfb.h"

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRGPA',0,ZHOOK_HANDLE)
!      -----------------------------------------------------------

I3DINI=0
LLINOR = .TRUE.

!        0.1 Compute geographical wind from Vorticity, Divergence & mean wind

IF (LELAM) THEN
  ALLOCATE(ZSPU(NFLSUR,NSPEC2))
  ALLOCATE(ZSPV(NFLSUR,NSPEC2))
  WRITE (NULOUT,*)' WRGPA : VOR,DIV + MEAN U,V --> U.GEO,V.GEO '
  CALL EVDUVGEO(SPVOR,SPDIV,SPUB,SPVB,ZSPU,ZSPV)
ENDIF

!*       1. FIND NUMBER OF FIELDS TO WRITE TO FILE
!           --------------------------------------

!        1.2 Count fields

IFLDSPG=0
! Orography :
IF (LLINOR) THEN
  IFLDSPG=IFLDSPG+1
ENDIF
! Ps and 3D fields :
IF (I3DINI == 0) THEN
  IFLDSPG = IFLDSPG + 1 + NF3D*NFLEVG + NCUFNR
ENDIF
! Take out the "X" part of divergence when set
IF (LNHX) THEN
  IFLDSPG = IFLDSPG - NFLEVG
ENDIF
! Remove Spectral GFL not Required in output
DO JGFL=1, YGFL%NUMFLDS
  IF (YGFLC(JGFL)%LSP) THEN
    IF (.NOT. YGFLC(JGFL)%LREQOUT) THEN
      IFLDSPG=IFLDSPG-NFLEVG
    ENDIF   
  ENDIF
ENDDO

!*       2. WRITE TO FILE
!           -------------

!        2.1 Setup various local variables related to file

IF (IFLDSPG > 0) THEN

  ALLOCATE(CLPREF(IFLDSPG),CLSUFF(IFLDSPG),ILEVG (IFLDSPG),IOLEV(IFLDSPG))
  IPT=0

! Orography :
  IF (LLINOR) THEN
    IPT=IPT+1
    CLPREF(IPT)=GFP_GFIS%CLNAME(1:4)
    ILEVG (IPT)=0
    CLSUFF(IPT)=GFP_GFIS%CLNAME(5:)
  ENDIF

! Ps and 3D fields :
  IF (I3DINI == 0) THEN
    IPT=IPT+1
    CLPREF(IPT)=YFASP%CLNAME(1:4)
    ILEVG (IPT)=0
    CLSUFF(IPT)=YFASP%CLNAME(5:)
    IF (NCUFNR>=1) THEN
      IPT=IPT+1
      CLPREF(IPT)=YFAFSP1%CLNAME(1:4)
      ILEVG (IPT)=0
      CLSUFF(IPT)=YFAFSP1%CLNAME(5:)
    ENDIF
    IF (NCUFNR>=2) THEN
      IPT=IPT+1
      CLPREF(IPT)=YFAFSP2%CLNAME(1:4)
      ILEVG (IPT)=0
      CLSUFF(IPT)=YFAFSP2%CLNAME(5:)
    ENDIF
    IF (NCUFNR>=3) THEN
      IPT=IPT+1
      CLPREF(IPT)=YFAFSP3%CLNAME(1:4)
      ILEVG (IPT)=0
      CLSUFF(IPT)=YFAFSP3%CLNAME(5:)
    ENDIF
    IF (NCUFNR>=4) THEN
      IPT=IPT+1
      CLPREF(IPT)=YFAFSP4%CLNAME(1:4)
      ILEVG (IPT)=0
      CLSUFF(IPT)=YFAFSP4%CLNAME(5:)
    ENDIF
    IF (NCUFNR>=5) THEN
      IPT=IPT+1
      CLPREF(IPT)=YFAFSP5%CLNAME(1:4)
      ILEVG (IPT)=0
      CLSUFF(IPT)=YFAFSP5%CLNAME(5:)
    ENDIF
    IF (NF3D > 0) THEN
      CLPREF(IPT+1:)='S   '
      DO JFLD=IPT+1, IFLDSPG
        ILEVG (JFLD) = MOD(JFLD-(IPT+1),NFLEVG) + 1
      ENDDO 
!     Psi & Khi or U & V :
      IF (LELAM) THEN
        CLSUFF(IPT+1:IPT+NFLEVG)=YFAUGEO%CLNAME(1:12)
        CLSUFF(IPT+NFLEVG+1:IPT+2*NFLEVG)=YFAVGEO%CLNAME(1:12)
      ELSE
        CLSUFF(IPT+1:IPT+NFLEVG)=YFAPSI%CLNAME(1:12)
        CLSUFF(IPT+NFLEVG+1:IPT+2*NFLEVG)=YFAKHI%CLNAME(1:12)
      ENDIF
      IPT=IPT+2*NFLEVG
!     Temperature :
      CLSUFF(IPT+1:IPT+NFLEVG)=YFAT%CLNAME(1:12)
      IPT=IPT+NFLEVG
!     Pressure departure & Vertical divergence:
      IF (LNHDYN) THEN
        CLSUFF(IPT+1:IPT+NFLEVG)=YFAPD%CLNAME(1:12)
        CLSUFF(IPT+NFLEVG+1:IPT+2*NFLEVG)=YFAVD%CLNAME(1:12)
        IPT=IPT+2*NFLEVG
      ENDIF
!     Other prognostic variables :
      DO JGFL=1, YGFL%NUMFLDS
        IF (YGFLC(JGFL)%LSP) THEN
          IF (YGFLC(JGFL)%LREQOUT) THEN
             CLSUFF(IPT+1:IPT+NFLEVG)=YGFLC(JGFL)%CNAME(1:12)
             IPT=IPT+NFLEVG
          ENDIF   
        ENDIF
      ENDDO
    ENDIF
  ENDIF

  IF (IPT /= IFLDSPG) THEN
    CALL ABOR1('WRGPA : FIELDS DESCRIPTORS ARE UNCOMPLETE !')
  ENDIF 
  IF (NPRTRV > 1) THEN
    CALL ABOR1('WRGPA : should be re-written from sugridspa to be compatible with NPRTRV > 1')
  ENDIF 

  ALLOCATE(ZSPBUF(IFLDSPG,NSPEC2))
  ALLOCATE(ZGPBUF(NGPTOT,IFLDSPG))
  DO JFLD=1,IFLDSPG
    IFLDG=JFLD
    IF (CLSUFF(IFLDG) == GFP_GFIS%CLNAME(5:)) THEN
!             Orography :
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=SPOR(JSP)
      ENDDO
    ELSEIF (CLSUFF(IFLDG) == YFASP%CLNAME(5:)) THEN
!             Surface pressure :
      IF (LTWGRA) THEN
!               Write gradient w.r.t. surface pressure dJ/dps=dJ/(ps.dLogps)
        WRITE(NULOUT,*) ' CONVERTING GRAD/LOGSP INTO GRAD/SP'
        ALLOCATE(ZSPBUFTSP(NSPEC2),ZGDSP(NGPTOT),ZGD5SP(NGPTOT))
        ZSPBUFTSP(1:NSPEC2)=SPSP(1:NSPEC2)
        IF (LELAM) THEN
        CALL ESPEREE(1,1,ZSPBUFTSP,ZGDSP)
        ELSE
          CALL SPEREE(1,1,ZSPBUFTSP,ZGDSP)
        ENDIF
        IF (NCONF/100 /= 1) THEN
          ZSPBUFTSP(1:NSPEC2)=SP5SP(1:NSPEC2)
          IF (LELAM) THEN
          CALL ESPEREE(1,1,ZSPBUFTSP,ZGD5SP)
          ELSE
            CALL SPEREE(1,1,ZSPBUFTSP,ZGD5SP)
          ENDIF
        ELSE
!                 In variational, SP5SP is corrupted by COSJC and COSJG
!                 Use approximate Ps=1015hPa
          ZGD5SP(1:NGPTOT)=LOG(YRVAB%VP00)
        ENDIF
        ZGDSP(1:NGPTOT)=ZGDSP(1:NGPTOT)/EXP(ZGD5SP(1:NGPTOT))
        IF (LELAM) THEN
        CALL EREESPE(1,1,ZSPBUFTSP,ZGDSP)
        ELSE
          CALL REESPE(1,1,ZSPBUFTSP,ZGDSP)
        ENDIF
        DO JSP=1,NSPEC2
          ZSPBUF(JFLD,JSP)=ZSPBUFTSP(JSP)
        ENDDO
        DEALLOCATE(ZSPBUFTSP,ZGDSP,ZGD5SP)
      ELSE
        DO JSP=1,NSPEC2
          ZSPBUF(JFLD,JSP)=SPSP(JSP)
        ENDDO
      ENDIF
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=SPSP(JSP)
      ENDDO
    ELSEIF (CLSUFF(IFLDG) == YFAFSP1%CLNAME(5:) .AND. NCUFNR >=1) THEN
!             Filtered ln Ps nr 1 for monitoring the coupling updates 
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=RMCUFFP(JSP,0,1)
      ENDDO
    ELSEIF (CLSUFF(IFLDG) == YFAFSP2%CLNAME(5:) .AND. NCUFNR >=2) THEN
!             Filtered ln Ps nr 2 for monitoring the coupling updates 
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=RMCUFFP(JSP,0,2)
      ENDDO
    ELSEIF (CLSUFF(IFLDG) == YFAFSP3%CLNAME(5:) .AND. NCUFNR >=3) THEN
!            Filtered ln Ps nr 3 for monitoring the coupling updates 
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=RMCUFFP(JSP,0,3)
      ENDDO
    ELSEIF (CLSUFF(IFLDG) == YFAFSP4%CLNAME(5:) .AND. NCUFNR >=4) THEN
!            Filtered ln Ps nr 4 for monitoring the coupling updates 
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=RMCUFFP(JSP,0,4)
      ENDDO
    ELSEIF (CLSUFF(IFLDG) == YFAFSP5%CLNAME(5:) .AND. NCUFNR >=5) THEN
!             Filtered ln Ps nr 5 for monitoring the coupling updates 
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=RMCUFFP(JSP,0,5)
      ENDDO
    ELSEIF (CLSUFF(IFLDG) == YFAUGEO%CLNAME(1:12)) THEN
!             Wind/x momentum
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=ZSPU(ILEVG(IFLDG),JSP)
      ENDDO
    ELSEIF (CLSUFF(IFLDG) == YFAVGEO%CLNAME(1:12)) THEN
!            Wind/y momentum :
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=ZSPV(ILEVG(IFLDG),JSP)
      ENDDO
    ELSEIF (CLSUFF(IFLDG) == YFAPSI%CLNAME(1:12)) THEN
!             Psi : 
      IF (LTWGRA) THEN
        IF (LGRVOL) THEN
          ZWGHT(1:NFLEVL)=1.0_JPRB/SIDELP(MYLEVS(1:NFLEVL))
        ELSE
          ZWGHT(1:NFLEVL)=1.0_JPRB
        ENDIF
        DO JSP=1,NSPEC2
          ZSPBUF(JFLD,JSP)=&
              & SPDIV(ILEVG(IFLDG),JSP)*RLAPDI(NVALUE(JSP))*&
              & ZWGHT(ILEVG(IFLDG))  
        ENDDO
      ELSE
        DO JSP=1,NSPEC2
          ZSPBUF(JFLD,JSP)=&
                & SPDIV(ILEVG(IFLDG),JSP)*RLAPIN(NVALUE(JSP))  
        ENDDO
      ENDIF
    ELSEIF (CLSUFF(IFLDG) == YFAKHI%CLNAME(1:12)) THEN
!             Khi :
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=&
            & SPVOR(ILEVG(IFLDG),JSP)*RLAPIN(NVALUE(JSP))  
      ENDDO
    ELSEIF (CLSUFF(IFLDG) == YFAT%CLNAME(1:12)) THEN
!             Temperature :
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=SPT(ILEVG(IFLDG),JSP)
      ENDDO
    ELSEIF (CLSUFF(IFLDG) == YFAPD%CLNAME(1:12)) THEN
!            NH Pressure departure :
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=SPSPD(ILEVG(IFLDG),JSP)
      ENDDO
    ELSEIF (CLSUFF(IFLDG) == YFAVD%CLNAME(1:12)) THEN
!             NH vertical divergence :
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=SPSVD(ILEVG(IFLDG),JSP)
      ENDDO
    ELSE
!             Other prognostic variables :
      DO JGFL=1, YGFL%NUMFLDS
        IF (YGFLC(JGFL)%LSP) THEN
          IF (CLSUFF(IFLDG) == YGFLC(JGFL)%CNAME(1:12)) THEN
            DO JSP=1,NSPEC2
              ZSPBUF(JFLD,JSP) = &
                    & SPGFL(ILEVG(IFLDG),JSP,YGFLC(JGFL)%MPSP)  
            ENDDO
          ENDIF
        ENDIF
      ENDDO
    ENDIF
  ENDDO 
  IF (LELAM) THEN
  CALL ESPEREE(IFLDSPG,IFLDSPG,ZSPBUF,ZGPBUF)
  ELSE
    CALL SPEREE(IFLDSPG,IFLDSPG,ZSPBUF,ZGPBUF)
  ENDIF
  DEALLOCATE(ZSPBUF)

  DO JFLD=1,IFLDSPG
    IOLEV(JFLD)=ILEVG(JFLD) + NIOLEVG - NFLEVG
  ENDDO 
  CALL WRGP2FA(ZGPBUF,CLPREF,ILEVG,CLSUFF,IFLDSPG,KUNIT)
  DEALLOCATE(CLPREF,CLSUFF,ILEVG,IOLEV)
  IF(ALLOCATED(ZGPBUF)) DEALLOCATE(ZGPBUF)

ENDIF ! (IFLDSPG > 0)

!        2.2 Release conditionnally allocated arrays

IF (LELAM) THEN
  DEALLOCATE(ZSPU)
  DEALLOCATE(ZSPV)
ENDIF

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRGPA',1,ZHOOK_HANDLE)
END SUBROUTINE WRGPA
