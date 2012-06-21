SUBROUTINE TRSTOM(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,&
                  &PPVOR,PPDIV,PPT,PPQ,PPO3,PPSP,&
                  &KTYPE,LDFULLM,LDNEEDPS)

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
!        D.Dent     : 00-09-01  MPE to MPL conversion
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,LGPQ     ,LSPO3
USE YOMCT0   , ONLY : NPROC    ,NPRTRN,  NPRTRV,  NPRTRW
USE YOMMP    , ONLY : NPRCIDS  ,NLAGB    ,NPTRSV   ,NCOMBFLEN,   &
            &NPTRSVF  ,NUMLL    ,NPTRLL   ,&
            &NPSURF   ,NPSP     ,MYSETV    ,MYSETN    ,&
            &NSPEC2V   ,NSPEC2VF,MYSETW    ,MYSETM   ,MYPROC   ,LIMP
USE YOMTAG   , ONLY : MTAGSM
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE


IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KTYPE
LOGICAL,INTENT(IN) :: LDFULLM,LDNEEDPS

REAL_B,INTENT(IN)    :: PSPVORG(:,:), PSPDIVG(:,:)
REAL_B,INTENT(IN)    :: PSPTG  (:,:), PSPQG  (:,:)
REAL_B,INTENT(IN)    :: PSPO3G (:,:), PSPSPG (:)

REAL_B,INTENT(OUT)   :: PPVOR(:,:),PPDIV(:,:)
REAL_B,INTENT(OUT)   :: PPT  (:,:),PPQ  (:,:)
REAL_B,INTENT(OUT)   :: PPO3 (:,:),PPSP (:)


! === END OF INTERFACE BLOCK ===
REAL_B,ALLOCATABLE :: ZCOMBUFS(:,:),ZCOMBUFR(:,:)
INTEGER_M :: IPTRSV(NPRTRN+1)
INTEGER_M :: ISENT    (NPRTRV-1)
INTEGER_M :: IRCVD    (NPRTRV-1)
INTEGER_M :: ISENDTOT (NPRTRV-1)
INTEGER_M :: IRECVTOT (NPRTRV-1)
INTEGER_M :: ISENDREQ (NPRTRV-1)
INTEGER_M :: IRECVREQ (NPRTRV-1)
INTEGER_M :: ISEND_START (NPRTRV-1)
INTEGER_M :: ISEND_LEVELS(NPRTRV-1)
INTEGER_M :: IBUFLEFT (NPRTRV-1)
INTEGER_M :: IRECV_START
INTEGER_M :: IRECV_END

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDONE

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILRECV, INSFREC, IPOS, IRECV, &
             &IRECVSET, ISEND, ISENDSET, ISP, ISPEC2V, ILEVMIN, &
             &IVERLL, JL, JR, JROCB, JSP, JVERSP, ILEV, IISP, &
             &IBUFLENR, IBUFLENS, &
             &IPROCS_COMM_MAX, ICOMBFLEN, IHEAD, IMINIMUM, ISPNUM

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

!    message-passing is necessary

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

!   set up tables

  IBUFLENR=0
  IBUFLENS=0
  ILEVMIN=ISPEC2V
  DO JROCB=1,NPRTRV-1
    JR=JROCB
    ISENDSET=MYSENDSET(NPRTRN,MYSETN,JR)
    IRECVSET=MYRECVSET(NPRTRV,MYSETV,JR)
    IPOS=0
    IF (KTYPE /= 2) THEN
      IF (KTYPE /= 4) THEN
        IPOS=IPOS+1
      ENDIF
      IPOS=IPOS+2
      IF (.NOT.LGPQ.AND.KTYPE /= 4) THEN
        IPOS=IPOS+1
      ENDIF
      IF (LSPO3.AND.KTYPE /= 4) THEN
        IPOS=IPOS+1
      ENDIF
    ELSE
      IPOS=IPOS+1
    ENDIF
    ILEV=0
    IISP=0

    IF ((NPSP == 1.AND.KTYPE /= 3).OR.LDNEEDPS) THEN
      IISP=IISP+1
    ENDIF
    IF ((NPSURF(IRECVSET) == 1.AND.KTYPE /= 3).OR.LDNEEDPS) THEN
      ILEV=ILEV+1
    ENDIF
    ISEND_START(JR)=1
!        number of levels for each wave
    ISEND_LEVELS(JR)=NPTRLL(ISENDSET+1)-NPTRLL(ISENDSET)
!        buffer must be able to contain at least a minimum of one wave:
    IMINIMUM=ISEND_LEVELS(JR)*IPOS
    IRECVTOT(JR)=(IPTRSV(IRECVSET+1)-IPTRSV(IRECVSET))*(NFLEVL*IPOS+IISP)
    IF (IPTRSV(MYSETN) < IPTRSV(MYSETN+1)) THEN
      ISENDTOT(JR)=ISPEC2V*((NPTRLL(ISENDSET+1)-NPTRLL(ISENDSET))*IPOS+ILEV)
   ELSE
      ISENDTOT(JR)=0
    ENDIF
    IRCVD(JR)=0
    ISENT(JR)=0
    IBUFLENR=MAX(IBUFLENR,IRECVTOT(JR))
    IBUFLENS=MAX(IBUFLENS,ISENDTOT(JR))
  ENDDO

  IPROCS_COMM_MAX=NPRTRW*(NPRTRV-1)
  ICOMBFLEN=NCOMBFLEN/IPROCS_COMM_MAX
!      buffer must be able to hold at least one spectral field (NPSP=1)
  IF( ICOMBFLEN < ILEVMIN ) CALL ABOR1(' TRMTOS: NCOMBFLEN TOO SMALL')
!      determine number of waves which will fit into one message buffer
  IF (IBUFLENR > 0) ALLOCATE(ZCOMBUFR(-1:ICOMBFLEN,NPRTRV-1))
  IF (IBUFLENS > 0) ALLOCATE(ZCOMBUFS(-1:ICOMBFLEN,NPRTRV-1))
  IHEAD=2

  LLDONE=.FALSE.

!       Communicate with other processors

  DO WHILE( .NOT.LLDONE )

    LLDONE=.TRUE.
    IBUFLEFT(:)=ICOMBFLEN

!  For immediate send/recv, post receives first

    IF(LIMP) THEN

      DO JROCB=1,NPRTRV-1
        JR=JROCB
        IF( IRECVTOT(JR)-IRCVD(JR) > 0 )THEN
          IRECVSET=MYRECVSET(NPRTRN,MYSETN,JR)
          CALL SET2PE(IRECV,0,0,MYSETM,IRECVSET)
          IF (IPTRSV(MYSETN) < IPTRSV(MYSETN+1)) THEN
            CALL MPL_RECV(ZCOMBUFR(:,JR),KSOURCE=NPRCIDS(IRECV),&
             & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IRECVREQ(JR), &
             & KTAG=MTAGSM,CDSTRING='TRMTOS:')
          ENDIF
        ENDIF
      ENDDO

    ENDIF


    DO JROCB=1,NPRTRN-1
      JR=JROCB

! Check if we have data to send

      IF(ISENDTOT(JR)-ISENT(JR) > 0 )THEN


!*   copy data to be sent into ZCOMBUFS

        ISENDSET=MYSENDSET(NPRTRN,MYSETN,JR)
        CALL SET2PE(ISEND,0,0,MYSETM,ISENDSET)
        ZCOMBUFS(-1,JR)=ISEND_START(JR)
        IPOS=0
        ISPNUM=0

        IF ((NPSURF(ISENDSET) == 1.AND.KTYPE /= 3).OR.LDNEEDPS) THEN
          IF (ISENT(JR) == 0) THEN
            DO JSP=1,ISPEC2V
              IPOS=IPOS+1
              ZCOMBUFS(IPOS,JR)=PSPSPG(JSP)
            ENDDO
!             tell receiver that this message contains the extra field
            ZCOMBUFS(-1,JR)=0
            IBUFLEFT(JR)=IBUFLEFT(JR)-ISPEC2V
          ENDIF
        ENDIF

        DO JSP=1,ISPEC2V
          IF (IBUFLEFT(JR) < IMINIMUM) EXIT
          ISPNUM=ISPNUM+1
          IF (ISPNUM >= ISEND_START(JR)) THEN

            DO JL=NPTRLL(ISENDSET),NPTRLL(ISENDSET+1)-1
              IF (KTYPE /= 2) THEN
                IF (KTYPE /= 4) THEN
                  IPOS=IPOS+1
                  ZCOMBUFS(IPOS,JR)=PSPVORG(JL,JSP)
                ENDIF
                IPOS=IPOS+1
                ZCOMBUFS(IPOS,JR)=PSPDIVG(JL,JSP)
                IPOS=IPOS+1
                ZCOMBUFS(IPOS,JR)=PSPTG(JL,JSP)
                IF (.NOT.LGPQ.AND.KTYPE /= 4) THEN
                  IPOS=IPOS+1
                  ZCOMBUFS(IPOS,JR)=PSPQG(JL,JSP)
                ENDIF
                IF (LSPO3.AND.KTYPE /= 4) THEN
                  IPOS=IPOS+1
                  ZCOMBUFS(IPOS,JR)=PSPO3G(JL,JSP)
                ENDIF
              ELSE
                IPOS=IPOS+1
                ZCOMBUFS(IPOS,JR)=PSPTG(JL,JSP)
              ENDIF
            ENDDO
            IBUFLEFT(JR)=IBUFLEFT(JR)-IMINIMUM
          ENDIF
        ENDDO

        IF (IPOS > 0) THEN
          IF (IPOS > ICOMBFLEN)  CALL ABOR1(&
           &' TRSTOM: MESSAGE LONGER THAN BUFFER')

          ZCOMBUFS(0,JR)=ISPNUM
          ISEND_START(JR)=ISPNUM+1
          IF(LIMP) THEN
            CALL MPL_SEND(ZCOMBUFS(-1:IPOS,JR),KDEST=NPRCIDS(ISEND), &
           &   KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JR), &
           &   KTAG=MTAGSM,CDSTRING='TRSTOM:')
          ELSE
            CALL MPL_SEND(ZCOMBUFS(-1:IPOS,JR),KDEST=NPRCIDS(ISEND), &
                   & KTAG=MTAGSM,CDSTRING='TRSTOM:')
          ENDIF
          ISENT(JR) = ISENT(JR) + IPOS
          IF(ISENDTOT(JR)-ISENT(JR) > 0 )THEN
            LLDONE = .FALSE.
          ENDIF
        ENDIF

      ENDIF

      IF (IRECVTOT(JR)-IRCVD(JR) > 0 )THEN

        IRECVSET=MYRECVSET(NPRTRV,MYSETV,JR-NLAGB)
        CALL SET2PE(IRECV,0,0,MYSETW,IRECVSET)
        ILRECV=0
        INSFREC=IPTRSV(IRECVSET+1)-IPTRSV(IRECVSET)
        LLRECV=NUMLL(MYSETV) > 0.OR.((NPSP == 1.AND.KTYPE /= 3).OR.LDNEEDPS)
        IF (LLRECV.AND.INSFREC > 0) THEN

!*        receive message (if not empty)

          IF(LIMP) THEN
            CALL MPL_WAIT(ZCOMBUFR(:,JR),KREQUEST=IRECVREQ(JR), &
               &    KCOUNT=ILRECV,CDSTRING='TRMTOS: LIMP WAITS ')
          ELSE
            CALL MPL_RECV(ZCOMBUFR(:,JR),KSOURCE=NPRCIDS(IRECV),&
             & KTAG=MTAGSM,KOUNT=ILRECV,CDSTRING='TRSTOM:')
          ENDIF

!*        copy data from buffer to spectral arrays

          IRECV_START=ZCOMBUFR(-1,JR)
          IRECV_END  =ZCOMBUFR( 0,JR)
          IPOS=0
          ISPNUM=0
          IF (IRECV_START == 0 ) THEN
!            buffer contains extra surface spectral field
            DO JSP=IPTRSV(IRECVSET),IPTRSV(IRECVSET+1)-1
              IPOS=IPOS+1
              PPSP(JSP)=ZCOMBUFR(IPOS,JR)
            ENDDO
            IRECV_START = 1
          ENDIF

          DO JSP=IPTRSV(IRECVSET),IPTRSV(IRECVSET+1)-1
            IF (ISPNUM == IRECV_END) EXIT
            ISPNUM=ISPNUM+1
            IF (ISPNUM >= IRECV_START) THEN

              DO JL=1,NFLEVL
                IF (KTYPE /= 2) THEN
                  IF (KTYPE /= 4) THEN
                    IPOS=IPOS+1
                    PPVOR(JL,JSP)=ZCOMBUFR(IPOS,JR)
                  ENDIF
                  IPOS=IPOS+1
                  PPDIV(JL,JSP)=ZCOMBUFR(IPOS,JR)
                  IPOS=IPOS+1
                  PPT(JL,JSP)=ZCOMBUFR(IPOS,JR)
                  IF (.NOT.LGPQ.AND.KTYPE /= 4) THEN
                    IPOS=IPOS+1
                    PPQ(JL,JSP)=ZCOMBUFR(IPOS,JR)
                  ENDIF
                  IF (LSPO3.AND.KTYPE /= 4) THEN
                    IPOS=IPOS+1
                    PPO3(JL,JSP)=ZCOMBUFR(IPOS,JR)
                  ENDIF
                ELSE
                  IPOS=IPOS+1
                  PPT(JL,JSP)=ZCOMBUFR(IPOS,JR)
                ENDIF
              ENDDO
            ENDIF
          ENDDO

          IF (ILRECV /= IPOS+IHEAD) THEN
            WRITE(NULOUT,*) MYSETV,'receiving',ILRECV,'expected',IPOS
            CALL ABOR1('TRSTOM: RECEIVED MESSAGE NOT CORRECT LENGTH')
          ENDIF

          IRCVD(JR) = IRCVD(JR)+IPOS
          IF( IRECVTOT(JR)-IRCVD(JR) > 0 )THEN
            LLDONE = .FALSE.
          ENDIF

          IF(LIMP)THEN
            IF(ISENT(JR) > 0) THEN
              CALL MPL_WAIT(ZCOMBUFS(:,JR),KREQUEST=ISENDREQ(JR), &
              & CDSTRING='TRGTOL: ERROR IN MPL_WAIT FOR SENDS')
            ENDIF
          ENDIF

        ENDIF

      ENDIF

    ENDDO

  ENDDO

  IF (ICOMBFLEN > 0) DEALLOCATE(ZCOMBUFS)
  IF (ICOMBFLEN > 0) DEALLOCATE(ZCOMBUFR)

! Perform barrier synchronisation to guarantee all processors have
! completed communication

  IF( NPROC > 1 )THEN
    CALL MPL_BARRIER(CDSTRING='TRSTOM:')
  ENDIF

ENDIF

RETURN
END SUBROUTINE TRSTOM
