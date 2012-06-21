SUBROUTINE TRSTOM(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,&
                  &PPVOR,PPDIV,PPT,PPQ,PPO3,PPSP,&
                  &KBUFLEN,KTYPE,LDFULLM,LDNEEDPS)

!**** *trstom * - Transposition from vertical to horizontal spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXXG arrays to SPxx arrays.
!              The semi-implicit calculations require vertical
!              columns of SPT, SPDIV, and restructured SPSP.
!              This routine is called during the spectral computations.
!              This routine is the inverse of TRMTOS.


!**   Interface.
!     ----------
!        *call* *trstom(...)

!        Explicit arguments : PSPVORG - vorticity columns
!        -------------------- PSPDIVG - divergence columns
!                             PSPTG   - temperature columns
!                             PSPQG   - humidity columns
!                             PSPO3G  - ozone columns
!                             PSPSPG  - surface pressure
!                             PPVOR   - distributed vorticity
!                             PPDIV   - distributed divergence
!                             PPT     - distributed temperature
!                             PPQ     - distributed humidity
!                             PPO3    - distributed ozone
!                             PPSP    - distributed surface pressure
!                             KBUFLEN - size of communication buffer
!                             KTYPE   - 1=transpose all fields
!                                       2=transpose T and Ps
!                                       3=do NOT transpose Ps
!                                       4=transpose only Div, T and Ps
!                             LDFULLM -  .T. if full m-columns are used
!                             LDNEEDPS-  .T. if all PE's recv Ps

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
!        L. Isaksen : 96-05-05 Use for cvar-calculations too (KTYPE),
!                              interface block, change data structure
!        L. Isaksen : 96-12-12 New KTYPE added
!        E. Holm    : 97-08-20 Ozone included
!        C. Fischer : 98-12-09 Remove doubly-used arrays npsurf, npsp for cy20
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,LGPQ     ,LSPO3
USE YOMCT0   , ONLY : NPROC    ,NPRTRN,  NPRTRV
USE YOMMP    , ONLY : NPRCIDS  ,NLAGB    ,NPTRSV   ,&
            &NPTRSVF  ,NUMLL    ,NPTRLL   ,&
            &NPSURF   ,NPSP     ,MYSETV    ,MYSETN    ,&
            &NSPEC2V   ,NSPEC2VF,MYSETW    ,MYSETM
USE YOMTAG   , ONLY : MTAGSM
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KBUFLEN,KTYPE
LOGICAL,INTENT(IN) :: LDFULLM,LDNEEDPS

REAL_B,INTENT(IN)    :: PSPVORG(:,:), PSPDIVG(:,:)
REAL_B,INTENT(IN)    :: PSPTG  (:,:), PSPQG  (:,:)
REAL_B,INTENT(IN)    :: PSPO3G (:,:), PSPSPG (:)

REAL_B,INTENT(OUT)   :: PPVOR(:,:),PPDIV(:,:)
REAL_B,INTENT(OUT)   :: PPT  (:,:),PPQ  (:,:)
REAL_B,INTENT(OUT)   :: PPO3 (:,:),PPSP (:)


! === END OF INTERFACE BLOCK ===
REAL_B :: ZCOMBUF(KBUFLEN)
INTEGER_M :: IPTRSV(NPRTRN+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, ILRECV, INSFREC, IPOS, IRECV, IRECVD,&
             &IRECVSET, ISEND, ISENDSET, ISP, ISPEC2V, &
             &ITAGR, IVERLL, JL, JROCB, JSP, JVERSP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLRECV
!     INTEGER FUNCTIONS
INTEGER_M :: MYSENDSET,MYRECVSET


!     ------------------------------------------------------------------

IF (NPRTRN == 1) THEN

!       If all PE's have all levels only a plain copy is necessary

  IF (KTYPE /= 2) THEN
    IF (KTYPE /= 4) THEN
      PPVOR(1:NFLEVG,:)=PSPVORG(1:NFLEVG,:)
    ENDIF
    PPDIV(1:NFLEVG,:)=PSPDIVG(1:NFLEVG,:)
    PPT(1:NFLEVG,:)=PSPTG(1:NFLEVG,:)
    IF (.NOT.LGPQ.AND.KTYPE /= 4) THEN
      PPQ(1:NFLEVG,:)=PSPQG(1:NFLEVG,:)
    ENDIF
    IF (LSPO3.AND.KTYPE /= 4) THEN
      PPO3(1:NFLEVG,:)=PSPO3G(1:NFLEVG,:)
    ENDIF
  ELSE
    PPT(1:NFLEVG,:)=PSPTG(1:NFLEVG,:)
  ENDIF
  IF (KTYPE /= 3.OR.LDNEEDPS) THEN
    PPSP(:)=PSPSPG(:)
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
    ISP=IPTRSV(MYSETN)-1+JVERSP
    DO JL=1,NFLEVL
      IVERLL=NPTRLL(MYSETN)-1+JL
      IF (KTYPE /= 2) THEN
        IF (KTYPE /= 4) THEN
          PPVOR(JL,ISP)=PSPVORG(IVERLL,JVERSP)
        ENDIF
        PPDIV(JL,ISP)=PSPDIVG(IVERLL,JVERSP)
        PPT(JL,ISP)=PSPTG(IVERLL,JVERSP)
        IF (.NOT.LGPQ.AND.KTYPE /= 4) THEN
          PPQ(JL,ISP)=PSPQG(IVERLL,JVERSP)
        ENDIF
        IF (LSPO3.AND.KTYPE /= 4) THEN
          PPO3(JL,ISP)=PSPO3G(IVERLL,JVERSP)
        ENDIF
      ELSE
        PPT(JL,ISP)=PSPTG(IVERLL,JVERSP)
      ENDIF
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  IF ((NPSP == 1.AND.KTYPE /= 3).OR.LDNEEDPS) THEN
    DO JVERSP=1,ISPEC2V
      ISP=IPTRSV(MYSETN)-1+JVERSP
      PPSP(ISP)=PSPSPG(JVERSP)
    ENDDO
  ENDIF

!       Communicate with other processors


  DO JROCB=1,NPRTRN-1+NLAGB

!*   copy data to be sent into ZCOMBUF

    IF (JROCB  <  NPRTRN) THEN

      ISENDSET=MYSENDSET(NPRTRN,MYSETN,JROCB)
      CALL SET2PE(ISEND,0,0,MYSETM,ISENDSET)
      IPOS=0
      DO JSP=1,ISPEC2V
        DO JL=NPTRLL(ISENDSET),NPTRLL(ISENDSET+1)-1
          IF (KTYPE /= 2) THEN
            IF (KTYPE /= 4) THEN
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PSPVORG(JL,JSP)
            ENDIF
            IPOS=IPOS+1
            ZCOMBUF(IPOS)=PSPDIVG(JL,JSP)
            IPOS=IPOS+1
            ZCOMBUF(IPOS)=PSPTG(JL,JSP)
            IF (.NOT.LGPQ.AND.KTYPE /= 4) THEN
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PSPQG(JL,JSP)
            ENDIF
            IF (LSPO3.AND.KTYPE /= 4) THEN
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PSPO3G(JL,JSP)
            ENDIF
          ELSE
            IPOS=IPOS+1
            ZCOMBUF(IPOS)=PSPTG(JL,JSP)
          ENDIF
        ENDDO
      ENDDO

      IF ((NPSURF(ISENDSET) == 1.AND.KTYPE /= 3).OR.LDNEEDPS) THEN
        DO JSP=1,ISPEC2V
          IPOS=IPOS+1
          ZCOMBUF(IPOS)=PSPSPG(JSP)
        ENDDO
      ENDIF

      IF (IPOS > 0) THEN
        IF (IPOS > KBUFLEN)  CALL ABOR1(&
         &' TRSTOM: MESSAGE LONGER THAN KBUFLEN')
        CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),MTAGSM,0,0,0,IERR)
        IF (IERR < 0) CALL ABOR1(' TRSTOM : ERROR IN MPE_SEND')
      ENDIF

    ENDIF

    IF (JROCB  >  NLAGB) THEN

      IRECVSET=MYRECVSET(NPRTRV,MYSETV,JROCB-NLAGB)
      CALL SET2PE(IRECV,0,0,MYSETW,IRECVSET)
      ILRECV=0
      INSFREC=IPTRSV(IRECVSET+1)-IPTRSV(IRECVSET)
      LLRECV=NUMLL(MYSETV) > 0.OR.((NPSP == 1.AND.KTYPE /= 3).OR.LDNEEDPS)
      IF (LLRECV.AND.INSFREC > 0) THEN

!*        receive message (if not empty)

        CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,NPRCIDS(IRECV),&
         &MTAGSM,0,0,0,ILRECV,IRECVD,ITAGR,IERR)
        IF (IERR < 0) CALL ABOR1(' TRSTOM : ERROR IN MPE_RECV')

!*        copy data from buffer to spectral arrays

        IPOS=0
        DO JSP=IPTRSV(IRECVSET),IPTRSV(IRECVSET+1)-1
          DO JL=1,NFLEVL
            IF (KTYPE /= 2) THEN
              IF (KTYPE /= 4) THEN
                IPOS=IPOS+1
                PPVOR(JL,JSP)=ZCOMBUF(IPOS)
              ENDIF
              IPOS=IPOS+1
              PPDIV(JL,JSP)=ZCOMBUF(IPOS)
              IPOS=IPOS+1
              PPT(JL,JSP)=ZCOMBUF(IPOS)
              IF (.NOT.LGPQ.AND.KTYPE /= 4) THEN
                IPOS=IPOS+1
                PPQ(JL,JSP)=ZCOMBUF(IPOS)
              ENDIF
              IF (LSPO3.AND.KTYPE /= 4) THEN
                IPOS=IPOS+1
                PPO3(JL,JSP)=ZCOMBUF(IPOS)
              ENDIF
            ELSE
              IPOS=IPOS+1
              PPT(JL,JSP)=ZCOMBUF(IPOS)
            ENDIF
          ENDDO
        ENDDO

        IF ((NPSP == 1.AND.KTYPE /= 3).OR.LDNEEDPS) THEN
          DO JSP=IPTRSV(IRECVSET),IPTRSV(IRECVSET+1)-1
            IPOS=IPOS+1
            PPSP(JSP)=ZCOMBUF(IPOS)
          ENDDO
        ENDIF

        IF (ILRECV /= IPOS) THEN
          WRITE(NULOUT,*) MYSETV,'receiving',ILRECV,'expected',IPOS
          CALL ABOR1('TRSTOM: RECEIVED MESSAGE NOT CORRECT LENGTH')
        ENDIF

      ENDIF

    ENDIF

  ENDDO

! Perform barrier synchronisation to guarantee all processors have
! completed communication

  IF( NPROC > 1 )THEN
    CALL MPE_BARRIER(IERR)
    IF( IERR /= 0 )THEN
      CALL ABOR1('TRSTOM: ERROR IN MPE_BARRIER')
    ENDIF
  ENDIF

ENDIF

RETURN
END SUBROUTINE TRSTOM
