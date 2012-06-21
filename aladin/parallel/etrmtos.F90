SUBROUTINE ETRMTOS(PPVOR,PPDIV,PPT,PPGFL,PPSP,PPSPD,PPSVD,PPSVDAUX,&
                   &PSPVORG,PSPDIVG,PSPTG,PSPGFLG,PSPSPG,&
                   &PSPSPDG,PSPSVDG,PSPSVDAUXG,KBUFLEN)

!**** *etrmtos * - transposition from horizontal to vertical spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXX arrays to SPxxG arrays.
!              The semi-implicit calculations require vertical
!              columns of PSPT, PSPDIV, and PSPSP.


!**   Interface.
!     ----------
!        *call* *etrmtos

!        Explicit arguments : PPVOR   -  distributed vorticity
!        -------------------- PPDIV   -  distributed divergence
!                             PPT     -  distributed temperature
!                             PPGFL   -  distributed spectral GFL
!                             PPSP    -  distributed surface pressure
!                             PPSPD   -  distributed pressure departure (NHS)
!                             PPSVD   -  distributed vertical divergence (NHS)
!                             PPSVDAUX - distributed auxiliary vert.div. (NHS)
!                             PSPVORG -  vorticity columns
!                             PSPDIVG -  divergence columns
!                             PSPTG   -  temperature columns
!                             PSPGFLG -  GFL columns
!                             PSPSPG  -  surface pressure
!                             PSPSPDG -  pressure departure columns
!                             PSPSVDG -  vertical divergence columns
!                             PSPSVDAUXG - auxiliary vert.div. columns
!                             KBUFLEN -  size of communication buffer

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
!        00-04-11 C.Fischer Phase with CY22T1_r2 (remove mysendn,mysendv etc)
!        01-03-16 C.Fischer new mpl message passing
!        01-03-16 M.Szczech ozone included
!        02-09-30 P. Smolikova : auxiliary variable for d4 in NH
!        03-04-14 A. Bogatchev : cleaning mis-typing errors after G.R.
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL
USE YOMDYNA  , ONLY : NVDVAR
USE YOMCT0   , ONLY : NPROC    ,NPRTRV   ,NPRTRN   ,LNHDYN
USE YOMMP    , ONLY : NPRCIDS  ,NPTRSV   ,&
            &NPTRLL   ,MYSETV   ,MYSETN   ,&
            &NPSURF   ,NPSP     ,NSPEC2V  ,MYSETW  ,MYSETM
USE YOMTAG   , ONLY : MTAGMS
USE YOMMPI   , ONLY : MREALT
USE YOM_YGFL , ONLY : YGFL
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

! * DUMMY:
INTEGER_M,INTENT(IN) :: KBUFLEN
REAL_B,INTENT(IN)  :: PPVOR(:,:),PPDIV(:,:)
REAL_B,INTENT(IN)  :: PPT(:,:),PPGFL  (:,:,:),PPSP(:)
REAL_B,INTENT(IN)  :: PPSPD(:,:),PPSVD(:,:)
REAL_B,INTENT(IN)  :: PPSVDAUX(:,:)
REAL_B,INTENT(OUT) :: PSPVORG(:,:),PSPDIVG (:,:)
REAL_B,INTENT(OUT) :: PSPTG (:,:),PSPGFLG(:,:,:)
REAL_B,INTENT(OUT) :: PSPSPG (:)
REAL_B,INTENT(OUT) :: PSPSPDG(:,:),PSPSVDG(:,:)
REAL_B,INTENT(OUT) :: PSPSVDAUXG(:,:)
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZCOMBUF(KBUFLEN)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: ILRECV, IPOS, IRECV, IRECVD, IRECVSET,&
             &ISEND, ISENDSET, ISP, IVERLL, JL, JROCB, &
             &JSP, JVERSP,JGFL

! * INTEGER FUNCTIONS:
INTEGER_M :: MYSENDSET,MYRECVSET

!     ------------------------------------------------------------------

IF (NPRTRV == 1) THEN

!       If all PE's have all levels only a plain copy is necessary

  PSPVORG(:,:)=PPVOR(:,:)
  PSPDIVG(:,:)=PPDIV(:,:)
  PSPTG  (:,:)=PPT  (:,:)
  IF (YGFL%NUMSPFLDS>0) THEN
    PSPGFLG(:,:,:)=PPGFL(:,:,:)
  ENDIF
  IF (LNHDYN) THEN
    PSPSPDG(:,:)=PPSPD(:,:)
    PSPSVDG(:,:)=PPSVD(:,:)
    IF (NVDVAR == 4) THEN
      PSPSVDAUXG(:,:)=PPSVDAUX(:,:)
    ENDIF
  ENDIF
  IF (NPSP == 1) THEN
    PSPSPG (:)=PPSP(:)
  ENDIF
ELSE

!  Transpose data used on local processor

!$OMP PARALLEL DO PRIVATE(JVERSP,ISP,JL,IVERLL)
  DO JVERSP=1,NSPEC2V
    ISP=NPTRSV(MYSETV)-1+JVERSP
    DO JL=1,NFLEVL
      IVERLL=NPTRLL(MYSETV)-1+JL
      PSPVORG(IVERLL,JVERSP)=PPVOR(JL,ISP)
      PSPDIVG(IVERLL,JVERSP)=PPDIV(JL,ISP)
      PSPTG(IVERLL,JVERSP)=PPT(JL,ISP)
      IF (YGFL%NUMSPFLDS>0) THEN
        PSPGFLG(IVERLL,JVERSP,:)=PPGFL(JL,ISP,:)
      ENDIF
      IF (LNHDYN) THEN
        PSPSPDG(IVERLL,JVERSP)=PPSPD(JL,ISP)
        PSPSVDG(IVERLL,JVERSP)=PPSVD(JL,ISP)
        IF (NVDVAR == 4) THEN
          PSPSVDAUXG(IVERLL,JVERSP)=PPSVDAUX(JL,ISP)
        ENDIF
      ENDIF
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  IF (NPSP == 1) THEN
    DO JVERSP=1,NSPEC2V
      ISP=NPTRSV(MYSETV)-1+JVERSP
      PSPSPG(JVERSP)=PPSP(ISP)
    ENDDO
  ENDIF
ENDIF


DO JROCB=1,NPRTRV-1

!*      Copy data to be sent into communication buffer


    ISENDSET=MYSENDSET(NPRTRV,MYSETV,JROCB)
    CALL SET2PE(ISEND,0,0,MYSETW,ISENDSET)
    IPOS=0
    DO JSP=NPTRSV(ISENDSET),NPTRSV(ISENDSET+1)-1
      DO JL=1,NFLEVL
        IPOS=IPOS+1
        ZCOMBUF(IPOS)=PPVOR(JL,JSP)
        IPOS=IPOS+1
        ZCOMBUF(IPOS)=PPDIV(JL,JSP)
        IPOS=IPOS+1
        ZCOMBUF(IPOS)=PPT(JL,JSP)
        IF (YGFL%NUMSPFLDS > 0) THEN
            IF (UBOUND(PPGFL,3) < YGFL%NUMSPFLDS)&
             & CALL ABOR1('ETRMTOS: PPGFL TOO SMALL')
            DO JGFL=1,YGFL%NUMSPFLDS
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PPGFL(JL,JSP,JGFL)
            ENDDO
        ENDIF
        IF (LNHDYN) THEN
          IPOS=IPOS+1
          ZCOMBUF(IPOS)=PPSPD(JL,JSP)
          IPOS=IPOS+1
          ZCOMBUF(IPOS)=PPSVD(JL,JSP)
          IF (NVDVAR == 4) THEN
            IPOS=IPOS+1
            ZCOMBUF(IPOS)=PPSVDAUX(JL,JSP)
          ENDIF
        ENDIF
      ENDDO
    ENDDO

    IF (NPSP == 1) THEN
      DO JSP=NPTRSV(ISENDSET),NPTRSV(ISENDSET+1)-1
        IPOS=IPOS+1
        ZCOMBUF(IPOS)=PPSP(JSP)
      ENDDO
    ENDIF

    IF (IPOS > 0) THEN
      IF (IPOS > KBUFLEN) CALL ABOR1(' ETRMTOS: MESSAGE LONGER THAN KBUFLEN')
      CALL MPL_SEND(ZCOMBUF(1:IPOS),KDEST=NPRCIDS(ISEND),KTAG=MTAGMS,&
              &     CDSTRING='ETRMTOS:')
    ENDIF


    IRECVSET=MYRECVSET(NPRTRN,MYSETN,JROCB)
    CALL SET2PE(IRECV,0,0,MYSETM,IRECVSET)
    ILRECV=0
    IF (NPTRSV(MYSETN) < NPTRSV(MYSETN+1)) THEN

!*          receive message (if not empty)

      CALL MPL_RECV(ZCOMBUF(1:KBUFLEN),KSOURCE=NPRCIDS(IRECV),KTAG=MTAGMS,&
       & KOUNT=ILRECV,KFROM=IRECVD,CDSTRING='ETRMTOS:')


!*          copy data from buffer global vertical arrays

      IPOS=0
      DO JSP=1,NSPEC2V
        DO JL=NPTRLL(IRECVSET),NPTRLL(IRECVSET+1)-1
          IPOS=IPOS+1
          PSPVORG(JL,JSP)=ZCOMBUF(IPOS)
          IPOS=IPOS+1
          PSPDIVG(JL,JSP)=ZCOMBUF(IPOS)
          IPOS=IPOS+1
          PSPTG(JL,JSP)=ZCOMBUF(IPOS)
          IF (YGFL%NUMSPFLDS > 0) THEN
           IF (UBOUND(PSPGFLG,3) < YGFL%NUMSPFLDS)&
            & CALL ABOR1('ETRMTOS: PSPGFLG TOO SMALL')
           DO JGFL=1,YGFL%NUMSPFLDS
             IPOS=IPOS+1
             PSPGFLG(JL,JSP,JGFL)=ZCOMBUF(IPOS)
           ENDDO
          ENDIF
          IF (LNHDYN) THEN
            IPOS=IPOS+1
            PSPSPDG(JL,JSP)=ZCOMBUF(IPOS)
            IPOS=IPOS+1
            PSPSVDG(JL,JSP)=ZCOMBUF(IPOS)
            IF (NVDVAR == 4) THEN
              IPOS=IPOS+1
              PSPSVDAUXG(JL,JSP)=ZCOMBUF(IPOS)
            ENDIF
          ENDIF
        ENDDO
      ENDDO

      IF (NPSURF(IRECVSET) == 1) THEN
        DO JSP=1,NSPEC2V
          IPOS=IPOS+1
          PSPSPG(JSP)=ZCOMBUF(IPOS)
        ENDDO
      ENDIF

      IF (ILRECV /= IPOS) THEN
        WRITE(6,*) MYSETN,' receiving ',ILRECV,'expected',IPOS
        CALL ABOR1('ETRMTOS: RECEIVED MESSAGE NOT CORRECT LENGTH')
      ENDIF

    ENDIF


ENDDO

! Perform barrier synchronisation to guarantee all processors have
! completed communication

IF ( NPRTRV > 1 .AND. NPROC > 1 ) THEN
  CALL MPL_BARRIER(CDSTRING='ETRMTOS:')

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ETRMTOS
