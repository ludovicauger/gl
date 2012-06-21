SUBROUTINE TRMTOS(PPVOR,PPDIV,PPT,PPQ,PPO3,PPSP,PSPVORG,PSPDIVG,&
                  &PSPTG,PSPQG,PSPO3G,PSPSPG,KBUFLEN,KTYPE,LDFULLM)

!**** *trmtos * - Transposition from horizontal to vertical spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXX arrays to SPxxG arrays.
!              The semi-implicit calculations require vertical
!              columns of PSPT, PSPDIV, and PSPSP.
!              This is done during the spectral space calculations.
!              This routine is the inverse of TRSTOM.


!**   Interface.
!     ----------
!        *call* *trmtos

!        Explicit arguments : PPVOR   -  distributed vorticity
!        -------------------- PPDIV   -  distributed divergence
!                             PPT     -  distributed temperature
!                             PPQ     -  distributed humidity
!                             PPO3    -  distributed ozone
!                             PPSP    -  distributed surface pressure
!                             PSPVORG -  vorticity columns
!                             PSPDIVG -  divergence columns
!                             PSPTG   -  temperature columns
!                             PSPQG   -  humidity columns
!                             PSPO3G  -  ozone columns
!                             PSPSPG  -  surface pressure
!                             KBUFLEN -  size of communication buffer
!                             KTYPE   -  1=transpose all fields
!                                        2=transpose T and Ps
!                                        3=do NOT transpose Ps
!                                        4=transpose only Div, T and Ps
!                             LDFULLM -  .T. if full m-columns are used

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
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original   : 95-10-01 
!        L. Isaksen : 96-02-20 NFLSURL,NFLSURG -> NFLSUR,NFLEVG
!        L. Isaksen : 96-05-05 Use for cvar-calculations too (KTYPE),
!                              interface block ,change data strucure
!        L. Isaksen : 96-12-12 New KTYPE added
!        E. Holm    : 97-08-20 Ozone included
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,LGPQ     ,LSPO3
USE YOMCT0   , ONLY : NPROC    ,NPRTRV   ,NPRTRN
USE YOMMP    , ONLY : NPRCIDS  ,NLAGB    ,NPTRSV   ,&
            &MYSETV   ,MYSETN   ,NPTRSVF  ,NPTRLL   ,&
            &NPSURF   ,NPSP     ,NSPEC2V  ,NSPEC2VF ,&
            &MYSETW   ,MYSETM
USE YOMTAG   , ONLY : MTAGMS
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


INTEGER_M,INTENT(IN) :: KBUFLEN,KTYPE
LOGICAL,INTENT(IN) :: LDFULLM

REAL_B,INTENT(IN)    :: PPVOR(:,:),PPDIV(:,:)
REAL_B,INTENT(IN)    :: PPT  (:,:),PPQ  (:,:)
REAL_B,INTENT(IN)    :: PPO3 (:,:),PPSP (:)
REAL_B,INTENT(OUT)   :: PSPVORG(:,:),PSPDIVG(:,:)
REAL_B,INTENT(OUT)   :: PSPTG  (:,:),PSPQG  (:,:)
REAL_B,INTENT(OUT)   :: PSPO3G (:,:),PSPSPG (:)


! === END OF INTERFACE BLOCK ===
REAL_B :: ZCOMBUF(KBUFLEN)
INTEGER_M :: IPTRSV(NPRTRV+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, ILRECV, IPOS, IRECV, IRECVD, IRECVSET,&
             &ISEND, ISENDSET, ISP, ISPEC2V, IVERLL, JL, &
             &JROCB, JSP, JVERSP
!     INTEGER FUNCTIONS
INTEGER_M :: MYSENDSET,MYRECVSET


!     ------------------------------------------------------------------

IF (NPRTRV == 1) THEN

!       If all PE's have all levels only a plain copy is necessary

  IF (KTYPE /= 2) THEN
    IF (KTYPE /= 4) THEN
      PSPVORG(1:NFLEVG,:)=PPVOR(1:NFLEVG,:)
    ENDIF
    PSPDIVG(1:NFLEVG,:)=PPDIV(1:NFLEVG,:)
    PSPTG  (1:NFLEVG,:)=PPT  (1:NFLEVG,:)
    IF (.NOT.LGPQ.AND.KTYPE /= 4) THEN
      PSPQG(1:NFLEVG,:)=PPQ(1:NFLEVG,:)
    ENDIF
    IF (LSPO3.AND.KTYPE /= 4) THEN
      PSPO3G(1:NFLEVG,:)=PPO3(1:NFLEVG,:)
    ENDIF
  ELSE
    PSPTG(1:NFLEVG,:)=PPT(1:NFLEVG,:)
  ENDIF
  IF (NPSP == 1.AND.KTYPE /= 3) THEN
    PSPSPG(:)=PPSP(:)
  ENDIF
ELSE
  IF (LDFULLM) THEN
    ISPEC2V=NSPEC2VF
    IPTRSV(:)=NPTRSVF(:)
  ELSE
    ISPEC2V=NSPEC2V
    IPTRSV(:)=NPTRSV(:)
  ENDIF

!       Transpose data used on local processor

!$OMP PARALLEL DO PRIVATE(JVERSP,ISP,JL,IVERLL)
  DO JVERSP=1,ISPEC2V
    ISP=IPTRSV(MYSETV)-1+JVERSP
    DO JL=1,NFLEVL
      IVERLL=NPTRLL(MYSETV)-1+JL
      IF (KTYPE /= 2) THEN
        IF (KTYPE /= 4) THEN
          PSPVORG(IVERLL,JVERSP)=PPVOR(JL,ISP)
        ENDIF
        PSPDIVG(IVERLL,JVERSP)=PPDIV(JL,ISP)
        PSPTG(IVERLL,JVERSP)=PPT(JL,ISP)
        IF (.NOT.LGPQ.AND.KTYPE /= 4) THEN
          PSPQG(IVERLL,JVERSP)=PPQ(JL,ISP)
        ENDIF
        IF (LSPO3.AND.KTYPE /= 4) THEN
          PSPO3G(1:NFLEVG,:)=PPO3(1:NFLEVG,:)
        ENDIF
      ELSE
        PSPTG(IVERLL,JVERSP)=PPT(JL,ISP)
      ENDIF
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  IF (NPSP == 1.AND.KTYPE /= 3) THEN
    DO JVERSP=1,ISPEC2V
      ISP=IPTRSV(MYSETV)-1+JVERSP
      PSPSPG(JVERSP)=PPSP(ISP)
    ENDDO
  ENDIF


  DO JROCB=1,NPRTRV-1+NLAGB

!*      Copy data to be sent into communication buffer

    IF (JROCB < NPRTRV) THEN

      ISENDSET=MYSENDSET(NPRTRV,MYSETV,JROCB)
      CALL SET2PE(ISEND,0,0,MYSETW,ISENDSET)
      IPOS=0
      DO JSP=IPTRSV(ISENDSET),IPTRSV(ISENDSET+1)-1
        DO JL=1,NFLEVL
          IF (KTYPE /= 2) THEN
            IF (KTYPE /= 4) THEN
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PPVOR(JL,JSP)
            ENDIF
            IPOS=IPOS+1
            ZCOMBUF(IPOS)=PPDIV(JL,JSP)
            IPOS=IPOS+1
            ZCOMBUF(IPOS)=PPT(JL,JSP)
            IF (.NOT.LGPQ.AND.KTYPE /= 4) THEN
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PPQ(JL,JSP)
            ENDIF
            IF (LSPO3.AND.KTYPE /= 4) THEN
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PPO3(JL,JSP)
            ENDIF
          ELSE
            IPOS=IPOS+1
            ZCOMBUF(IPOS)=PPT(JL,JSP)
          ENDIF
        ENDDO
      ENDDO

      IF (NPSP == 1.AND.KTYPE /= 3) THEN
        DO JSP=IPTRSV(ISENDSET),IPTRSV(ISENDSET+1)-1
          IPOS=IPOS+1
          ZCOMBUF(IPOS)=PPSP(JSP)
        ENDDO
      ENDIF

      IF (IPOS > 0) THEN
        IF (IPOS > KBUFLEN) CALL ABOR1(&
         &' TRMTOS: MESSAGE LONGER THAN KBUFLEN')
        CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),MTAGMS,0,0,0,IERR)
        IF (IERR < 0)  CALL ABOR1(' TRMTOS : ERROR IN MPE_SEND')
      ENDIF

    ENDIF

    IF (JROCB > NLAGB) THEN

      IRECVSET=MYRECVSET(NPRTRN,MYSETN,JROCB-NLAGB)
      CALL SET2PE(IRECV,0,0,MYSETM,IRECVSET)
      ILRECV=0
      IF (IPTRSV(MYSETN) < IPTRSV(MYSETN+1)) THEN

!*          receive message (if not empty)

        CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,NPRCIDS(IRECV),&
         &MTAGMS,0,0,0,ILRECV,IRECVD,MTAGMS,IERR)
        IF (IERR < 0)  CALL ABOR1(' TRMTOS : ERROR IN MPE_RECV')

!*          copy data from buffer global vertical arrays

        IPOS=0
        DO JSP=1,ISPEC2V
          DO JL=NPTRLL(IRECVSET),NPTRLL(IRECVSET+1)-1
            IF (KTYPE /= 2) THEN
              IF (KTYPE /= 4) THEN
                IPOS=IPOS+1
                PSPVORG(JL,JSP)=ZCOMBUF(IPOS)
              ENDIF
              IPOS=IPOS+1
              PSPDIVG(JL,JSP)=ZCOMBUF(IPOS)
              IPOS=IPOS+1
              PSPTG(JL,JSP)=ZCOMBUF(IPOS)
              IF (.NOT.LGPQ.AND.KTYPE /= 4) THEN
                IPOS=IPOS+1
                PSPQG(JL,JSP)=ZCOMBUF(IPOS)
              ENDIF
              IF (LSPO3.AND.KTYPE /= 4) THEN
                IPOS=IPOS+1
                PSPO3G(JL,JSP)=ZCOMBUF(IPOS)
              ENDIF
            ELSE
              IPOS=IPOS+1
              PSPTG(JL,JSP)=ZCOMBUF(IPOS)
            ENDIF
          ENDDO
        ENDDO

        IF (NPSURF(IRECVSET) == 1.AND.KTYPE /= 3) THEN
          DO JSP=1,ISPEC2V
            IPOS=IPOS+1
            PSPSPG(JSP)=ZCOMBUF(IPOS)
          ENDDO
        ENDIF

        IF (ILRECV /= IPOS) THEN
          WRITE(NULOUT,*) MYSETN,' receiving ',ILRECV,'expected',IPOS
          CALL ABOR1('TRMTOS: RECEIVED MESSAGE NOT CORRECT LENGTH')
        ENDIF

      ENDIF

    ENDIF

  ENDDO

! Perform barrier synchronisation to guarantee all processors have
! completed communication

  IF( NPROC > 1 )THEN
    CALL MPE_BARRIER(IERR)
    IF( IERR /= 0 )THEN
      CALL ABOR1('TRMTOS: ERROR IN MPE_BARRIER')
    ENDIF
  ENDIF

ENDIF

RETURN
END SUBROUTINE TRMTOS
