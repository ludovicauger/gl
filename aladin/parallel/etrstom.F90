SUBROUTINE ETRSTOM(PSPVORG,PSPDIVG,PSPTG,PSPGFLG,PSPSPG,&
 & PSPSPDG,PSPSVDG,PSPSVDAUXG,&
 & PPVOR,PPDIV,PPT,PPGFL,PPSP,PPSPD,PPSVD,&
 & PPSVDAUX,KBUFLEN)  

!**** *etrstom * - transposition from vertical to horizontal spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXXG arrays to SPxx arrays.
!              The semi-implicit calculations require vertical
!              columns of SPT, SPDIV, and restructured SPSP.

!**   Interface.
!     ----------
!        *call* *etrstom

!        Explicit arguments : PSPVORG - vorticity columns
!        -------------------- PSPDIVG - divergence columns
!                             PSPTG   - temperature columns
!                             PSPGFLG - GFL columns
!                             PSPSPG  - surface pressure
!                             PSPSPDG - pressure departure columns (NHS)
!                             PSPSVDG - pseudo-vertical divergence columns (NHS)
!                             PSPSVDAUXG - auxiliary vert.div. columns (NHS)
!                             PPVOR   - distributed vorticity
!                             PPDIV   - distributed divergence
!                             PPT     - distributed temperature
!                             PPGFL   - distributed humidity
!                             PPSP    - distributed surface pressure
!                             PPSPD   - distributed pressure departure
!                             PPSVD   - distributed pseudo-vertical divergence
!                             PPSVDAUX - auxiliary distr. vert. div.
!                             KBUFLEN - size of communication buffer

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original: 96-05-17
!        98-07_10 J. Boutahar Phasing with cy19 of arpege IFS
!        98-12-09 C.Fischer Phasing with CY20 (removal of NPROCB etc ...)
!        99-11-03 C.Fischer Phasing with CY21T2_r5 (OpenMP + barrier)
!        00-04-11 C.Fischer Phase with CY22T1_r2 (remove mysendn etc)
!        01-03-16 C.Fischer new mpl message passing
!        01-03-16 M. Szczech thermodynamical ozone
!        02-09-30 P. Smolikova : auxiliary variable for d4 in NH
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL
USE YOMDYNA  , ONLY : NVDVAR
USE YOMCT0   , ONLY : NPROC    ,NPRTRN   ,NPRTRV   ,LNHDYN
USE YOMMP    , ONLY : NPRCIDS  ,NPTRSV   ,&
 & NUMLL    ,NPTRLL   ,&
 & MYSETV   ,MYSETN   ,&
 & NPSURF   ,NPSP     ,NSPEC2V ,MYSETW   ,MYSETM  
USE YOMTAG   , ONLY : MTAGSM
USE YOM_YGFL , ONLY : YGFL
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

! * DUMMY:
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPVORG(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDIVG(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPTG(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPGFLG(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPSPG(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPSPDG(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPSVDG(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPSVDAUXG(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PPVOR(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PPDIV(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PPT(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPGFL(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PPSP(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PPSPD(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PPSVD(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PPSVDAUX(:,:) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBUFLEN 
! === END OF INTERFACE BLOCK ===
!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZCOMBUF(KBUFLEN)

INTEGER(KIND=JPIM) :: ILRECV, INSFREC, IPOS, IRECV, IRECVD,&
 & IRECVSET, ISEND, ISENDSET, ISP, IVERLL, &
 & JL, JROCB, JSP, JVERSP,JGFL  

! * INTEGER FUNCTIONS:
INTEGER(KIND=JPIM) :: MYSENDSET,MYRECVSET
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "set2pe.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRSTOM',0,ZHOOK_HANDLE)
IF (NPRTRN == 1) THEN

!       If all PE's have all levels only a plain copy is necessary

  PPVOR(:,:)=PSPVORG(:,:)
  PPDIV(:,:)=PSPDIVG(:,:)
  PPT(:,:)=PSPTG(:,:)
  IF (YGFL%NUMSPFLDS>0 ) THEN
    PPGFL(:,:,:)=PSPGFLG(:,:,:)
  ENDIF
  IF (NPSP == 1) THEN
    PPSP(:)=PSPSPG(:)
  ENDIF
  IF (LNHDYN) THEN
    PPSPD(:,:)=PSPSPDG(:,:)
    PPSVD(:,:)=PSPSVDG(:,:)
    IF (NVDVAR == 4) THEN
      PPSVDAUX(:,:)=PSPSVDAUXG(:,:)
    ENDIF
  ENDIF
ELSE

!  Transpose data used on local processor

!$OMP PARALLEL DO PRIVATE(JVERSP,ISP,JL,IVERLL)
  DO JVERSP=1,NSPEC2V
    ISP=NPTRSV(MYSETN)-1+JVERSP
    DO JL=1,NFLEVL
      IVERLL=NPTRLL(MYSETN)-1+JL
      PPVOR(JL,ISP)=PSPVORG(IVERLL,JVERSP)
      PPDIV(JL,ISP)=PSPDIVG(IVERLL,JVERSP)
      PPT(JL,ISP)=PSPTG(IVERLL,JVERSP)
      IF (YGFL%NUMSPFLDS>0) THEN
        PPGFL(JL,ISP,:)=PSPGFLG(IVERLL,JVERSP,:)
      ENDIF
      IF (LNHDYN) THEN
        PPSPD(JL,ISP)=PSPSPDG(IVERLL,JVERSP)
        PPSVD(JL,ISP)=PSPSVDG(IVERLL,JVERSP)
        IF (NVDVAR == 4) THEN
          PPSVDAUX(JL,ISP)=PSPSVDAUXG(IVERLL,JVERSP)
        ENDIF
      ENDIF
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  IF (NPSP == 1) THEN
    DO JVERSP=1,NSPEC2V
      ISP=NPTRSV(MYSETN)-1+JVERSP
      PPSP(ISP)=PSPSPG(JVERSP)
    ENDDO
  ENDIF
ENDIF

!     Communicate with other processors

DO JROCB=1,NPRTRN-1

!*   copy data to be sent into ZCOMBUF

  ISENDSET=MYSENDSET(NPRTRN,MYSETN,JROCB)
  CALL SET2PE(ISEND,0,0,MYSETM,ISENDSET)
  IPOS=0
  DO JSP=1,NSPEC2V
    DO JL=NPTRLL(ISENDSET),NPTRLL(ISENDSET+1)-1
      IPOS=IPOS+1
      ZCOMBUF(IPOS)=PSPVORG(JL,JSP)
      IPOS=IPOS+1
      ZCOMBUF(IPOS)=PSPDIVG(JL,JSP)
      IPOS=IPOS+1
      ZCOMBUF(IPOS)=PSPTG(JL,JSP)
      IF (YGFL%NUMSPFLDS > 0) THEN
        IF (UBOUND(PSPGFLG,3) < YGFL%NUMSPFLDS)&
         & CALL ABOR1('ETRSTOM: PPGFL TOO SMALL')  
        DO JGFL=1,YGFL%NUMSPFLDS
          IPOS=IPOS+1
          ZCOMBUF(IPOS)=PSPGFLG(JL,JSP,JGFL)
        ENDDO
      ENDIF
      IF (LNHDYN) THEN
        IPOS=IPOS+1
        ZCOMBUF(IPOS)=PSPSPDG(JL,JSP)
        IPOS=IPOS+1
        ZCOMBUF(IPOS)=PSPSVDG(JL,JSP)
        IF (NVDVAR == 4) THEN
          IPOS=IPOS+1
          ZCOMBUF(IPOS)=PSPSVDAUXG(JL,JSP)
        ENDIF
      ENDIF
    ENDDO
  ENDDO

  IF (NPSURF(ISENDSET) == 1) THEN
    DO JSP=1,NSPEC2V
      IPOS=IPOS+1
      ZCOMBUF(IPOS)=PSPSPG(JSP)
    ENDDO
  ENDIF

  IF (IPOS > 0) THEN
    IF (IPOS > KBUFLEN) CALL ABOR1(' ETRSTOM: MESSAGE LONGER THAN KBUFLEN')
    CALL MPL_SEND(ZCOMBUF(1:IPOS),KDEST=NPRCIDS(ISEND),KTAG=MTAGSM,&
     & CDSTRING='ETRSTOM:')  
  ENDIF

  IRECVSET=MYRECVSET(NPRTRV,MYSETV,JROCB)
  CALL SET2PE(IRECV,0,0,MYSETW,IRECVSET)
  ILRECV=0
  INSFREC=NPTRSV(IRECVSET+1)-NPTRSV(IRECVSET)
  IF ((NUMLL(MYSETV) > 0.OR.NPSP == 1).AND.INSFREC > 0) THEN

!*        receive message (if not empty)

    CALL MPL_RECV(ZCOMBUF(1:KBUFLEN),KSOURCE=NPRCIDS(IRECV),KTAG=MTAGSM,&
     & KOUNT=ILRECV,KFROM=IRECVD,CDSTRING='ETRSTOM:')  

!*        copy data from buffer to spectral arrays

    IPOS=0
    DO JSP=NPTRSV(IRECVSET),NPTRSV(IRECVSET+1)-1
      DO JL=1,NFLEVL
        IPOS=IPOS+1
        PPVOR(JL,JSP)=ZCOMBUF(IPOS)
        IPOS=IPOS+1
        PPDIV(JL,JSP)=ZCOMBUF(IPOS)
        IPOS=IPOS+1
        PPT(JL,JSP)=ZCOMBUF(IPOS)
        IF (YGFL%NUMSPFLDS > 0) THEN
          IF (UBOUND(PPGFL,3) < YGFL%NUMSPFLDS)&
           & CALL ABOR1('ETRSTOM: PPGFL TOO SMALL')  
          DO JGFL=1,YGFL%NUMSPFLDS
            IPOS=IPOS+1
            PPGFL(JL,JSP,JGFL)=ZCOMBUF(IPOS)
          ENDDO
        ENDIF
        IF (LNHDYN) THEN
          IPOS=IPOS+1
          PPSPD(JL,JSP)=ZCOMBUF(IPOS)
          IPOS=IPOS+1
          PPSVD(JL,JSP)=ZCOMBUF(IPOS)
          IF (NVDVAR == 4) THEN
            IPOS=IPOS+1
            PPSVDAUX(JL,JSP)=ZCOMBUF(IPOS)
          ENDIF
        ENDIF
      ENDDO
    ENDDO

    IF (NPSP == 1) THEN
      DO JSP=NPTRSV(IRECVSET),NPTRSV(IRECVSET+1)-1
        IPOS=IPOS+1
        PPSP(JSP)=ZCOMBUF(IPOS)
      ENDDO
    ENDIF

    IF (ILRECV /= IPOS) THEN
      WRITE(6,*) MYSETV,'receiving',ILRECV,'expected',IPOS
      CALL ABOR1('ETRSTOM: RECEIVED MESSAGE NOT CORRECT LENGTH')
    ENDIF

  ENDIF

ENDDO

! Perform barrier synchronisation to guarantee all processors have
! completed communication

IF ( NPRTRN > 1 .AND. NPROC > 1 ) THEN
  CALL MPL_BARRIER(CDSTRING='ETRSTOM:')

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ETRSTOM',1,ZHOOK_HANDLE)
END SUBROUTINE ETRSTOM
