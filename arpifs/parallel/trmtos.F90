SUBROUTINE TRMTOS(PPVOR,PPDIV,PPT,PPQ,PPO3,PPSP,PSPVORG,PSPDIVG,&
                  &PSPTG,PSPQG,PSPO3G,PSPSPG,KTYPE,LDFULLM)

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
!        D.Dent     : 00-09-01  MPE to MPL conversion
!        D.Salmond  : 01-11-23 LIMP_NOOLAP Option for non-overlapping message
!                             passing and buffer packing
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,LGPQ     ,LSPO3
USE YOMCT0   , ONLY : NPROC    ,NPRTRV   ,NPRTRN   ,NPRTRW
USE YOMMP    , ONLY : NPRCIDS  ,NPTRSV   ,NCOMBFLEN, &
            &MYSETV   ,MYSETN   ,NPTRSVF  ,NPTRLL   ,&
            &NPSURF   ,NPSP     ,NSPEC2V  ,NSPEC2VF ,&
            &MYSETW   ,MYSETM   ,MYPROC   ,LIMP     ,LIMP_NOOLAP
USE YOMTAG   , ONLY : MTAGMS
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE

IMPLICIT NONE


INTEGER_M,INTENT(IN) :: KTYPE
LOGICAL,INTENT(IN) :: LDFULLM

REAL_B,INTENT(IN)    :: PPVOR(:,:),PPDIV(:,:)
REAL_B,INTENT(IN)    :: PPT  (:,:),PPQ  (:,:)
REAL_B,INTENT(IN)    :: PPO3 (:,:),PPSP (:)
REAL_B,INTENT(OUT)   :: PSPVORG(:,:),PSPDIVG(:,:)
REAL_B,INTENT(OUT)   :: PSPTG  (:,:),PSPQG  (:,:)
REAL_B,INTENT(OUT)   :: PSPO3G (:,:),PSPSPG (:)


! === END OF INTERFACE BLOCK ===
REAL_B,ALLOCATABLE :: ZCOMBUFS(:,:),ZCOMBUFR(:,:)
INTEGER_M :: IPTRSV(NPRTRV+1)
INTEGER_M :: ISENT    (NPRTRV-1)
INTEGER_M :: IRCVD    (NPRTRV-1)
INTEGER_M :: ISENDTOT (NPRTRV-1)
INTEGER_M :: IRECVTOT (NPRTRV-1)
INTEGER_M :: ISENDREQ (NPRTRV-1)
INTEGER_M :: IRECVREQ (NPRTRV-1)
INTEGER_M :: ISEND_START (NPRTRV-1)
INTEGER_M :: ISEND_TOTAL (NPRTRV-1)
INTEGER_M :: IBUFLEFT (NPRTRV-1)
INTEGER_M :: IRECV_START
INTEGER_M :: IRECV_END

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDONE
!     LOCAL REAL    SCALARS
!     LOCAL INTEGER SCALARS
INTEGER_M :: ILRECV(NPRTRV-1), IPOS, IRECV, IRECVSET,&
             &ISEND, ISENDSET, ISP, ISPEC2V, ISPECMIN, IVERLL, JL, &
             &JROCB, JR, JSP, JVERSP, ILEV, IISP, IBUFLENR, IBUFLENS, &
             &JS,    IPROCS_COMM_MAX, ICOMBFLEN, IHEAD, ISPNUM
INTEGER_M :: IMINIMUM (NPRTRV-1), JPOS(NPRTRV-1)
INTEGER_M :: ISENDCOUNT,IRECVCOUNT,J,INSEND,INRECV
INTEGER_M :: JSEND(NPRTRV-1),JRECV(NPRTRV-1)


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
!
!    message-passing is necessary

  IF (LDFULLM) THEN
    ISPEC2V=NSPEC2VF
    IPTRSV(:)=NPTRSVF(:)
  ELSE
    ISPEC2V=NSPEC2V
    IPTRSV(:)=NPTRSV(:)
  ENDIF

!       Transpose data used on local processor

CALL GSTATS(1112,0)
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
          PSPO3G(IVERLL,JVERSP)=PPO3(JL,ISP)
        ENDIF
      ELSE
        PSPTG(IVERLL,JVERSP)=PPT(JL,ISP)
      ENDIF
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1112,1)
  IF (NPSP == 1.AND.KTYPE /= 3) THEN
    DO JVERSP=1,ISPEC2V
      ISP=IPTRSV(MYSETV)-1+JVERSP
      PSPSPG(JVERSP)=PPSP(ISP)
    ENDDO
  ENDIF

!   set up tables

  IBUFLENR=0
  IBUFLENS=0
  ISPECMIN=0
  DO JROCB=1,NPRTRV-1
    JR=JROCB
    ISENDSET=MYSENDSET(NPRTRV,MYSETV,JR)
    IRECVSET=MYRECVSET(NPRTRN,MYSETN,JR)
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
    IF (NPSP == 1.AND.KTYPE /= 3) THEN
      ILEV=ILEV+1
    ENDIF
    IF (NPSURF(IRECVSET) == 1.AND.KTYPE /= 3) THEN
      IISP=IISP+1
    ENDIF
    ISEND_START(JR)=1
    ISEND_TOTAL(JR)=IPTRSV(ISENDSET+1)-IPTRSV(ISENDSET)
    ISPECMIN=MAX(ISPECMIN,(ISEND_TOTAL(JR)))
    IMINIMUM(JR)=NFLEVL*IPOS
    IBUFLEFT(JR)=0
    ISENDTOT(JR)=(IPTRSV(ISENDSET+1)-IPTRSV(ISENDSET))*(NFLEVL*IPOS+ILEV)
    IF (IPTRSV(MYSETN) < IPTRSV(MYSETN+1)) THEN
      IRECVTOT(JR)=ISPEC2V*((NPTRLL(IRECVSET+1)-NPTRLL(IRECVSET))*IPOS+IISP)
    ELSE
      IRECVTOT(JR)=0
    ENDIF
    IRCVD(JR)=0
    ISENT(JR)=0
    IBUFLENR=MAX(IBUFLENR,IRECVTOT(JR))
    IBUFLENS=MAX(IBUFLENS,ISENDTOT(JR))
  ENDDO

  IPROCS_COMM_MAX=NPRTRW*(NPRTRV-1)
  ICOMBFLEN=NCOMBFLEN/IPROCS_COMM_MAX
!      buffer must be able to hold at least one spectral field (NPSP=1)
  IF( ICOMBFLEN < ISPECMIN ) CALL ABOR1(' TRMTOS: NCOMBFLEN TOO SMALL')

  ISENDCOUNT=0
  IRECVCOUNT=0
  INSEND=0
  INRECV=0
  DO JR=1,NPRTRV-1
    ISENDCOUNT=MAX(ISENDCOUNT,ISENDTOT(JR))
    IRECVCOUNT=MAX(IRECVCOUNT,IRECVTOT(JR))
    IF(ISENDTOT(JR) > 0 )THEN
      INSEND=INSEND+1
      JSEND(INSEND)=JR
    ENDIF
    IF(IRECVTOT(JR) > 0 )THEN
      INRECV=INRECV+1
      JRECV(INRECV)=JR
    ENDIF
  ENDDO

IF(LIMP_NOOLAP)THEN
  IF (IBUFLENS > 0) ALLOCATE (ZCOMBUFS(-1:ISENDCOUNT,NPRTRV-1))
  IF (IBUFLENR > 0) ALLOCATE (ZCOMBUFR(-1:IRECVCOUNT,NPRTRV-1))
ELSE
  IF (IBUFLENR > 0) ALLOCATE(ZCOMBUFR(-1:ICOMBFLEN,NPRTRV-1))
  IF (IBUFLENS > 0) ALLOCATE(ZCOMBUFS(-1:ICOMBFLEN,NPRTRV-1))
ENDIF

  IHEAD=2

IF(LIMP_NOOLAP)THEN

!      Pack loop .................................................

  CALL GSTATS(1113,0)
  JPOS=0
!$OMP PARALLEL DO PRIVATE(J,JR,ISENDSET,IPOS,ISPNUM)  
  DO J=1,INSEND
    JR=JSEND(J)
    ISENDSET=MYSENDSET(NPRTRV,MYSETV,JR)
    ZCOMBUFS(-1,JR)=1
    IPOS=0
    ISPNUM=0
    CALL MTOS_PACK(JR,ISENDSET,IPOS,ISPNUM)
    ZCOMBUFS(0,JR)=ISPNUM
    JPOS(JR)=IPOS
  ENDDO
  CALL GSTATS(1113,1) 

!      Send/Recv loop .................................................
  CALL GSTATS(508,0)
  DO JR=1,NPRTRV-1
    IPOS=JPOS(JR)
    IF (IPOS > 0) THEN
      ISENDSET=MYSENDSET(NPRTRV,MYSETV,JR)
      CALL SET2PE(ISEND,0,0,MYSETW,ISENDSET)
      CALL MPL_SEND(ZCOMBUFS(-1:IPOS,JR),KDEST=NPRCIDS(ISEND), &
       & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JR), &
                   KTAG=MTAGMS,CDSTRING='TRMTOS:' )
    ENDIF

    IF( IRECVTOT(JR) > 0 )THEN
      IRECVSET=MYRECVSET(NPRTRN,MYSETN,JR)
      IF (IPTRSV(MYSETN) < IPTRSV(MYSETN+1)) THEN
        CALL SET2PE(IRECV,0,0,MYSETM,IRECVSET)
        CALL MPL_RECV(ZCOMBUFR(:,JR),KSOURCE=NPRCIDS(IRECV),&
         & KMP_TYPE=JP_BLOCKING_STANDARD,KOUNT=ILRECV(JR), &
         & KTAG=MTAGMS,CDSTRING='TRMTOS:')
      ENDIF
    ENDIF
    IF(IPOS > 0) THEN
      CALL MPL_WAIT(ZCOMBUFS(1:IPOS,JR),KREQUEST=ISENDREQ(JR), &
      & CDSTRING='TRMTOS: WAIT FOR SENDS')
    ENDIF
  ENDDO
  CALL GSTATS(508,1)

!      Unpack loop .................................................

  CALL GSTATS(1114,0)
!$OMP PARALLEL DO PRIVATE(J,JR,IRECVSET,IPOS,IRECV_START,IRECV_END)
  DO J=1,INRECV
    JR=JRECV(J)
    IRECVSET=MYRECVSET(NPRTRN,MYSETN,JR)
    IF (IPTRSV(MYSETN) < IPTRSV(MYSETN+1)) THEN
      IRECV_START=ZCOMBUFR(-1,JR)
      IRECV_END  =ZCOMBUFR( 0,JR)
      IPOS=0
      CALL MTOS_UNPACK(JR,IRECVSET,IPOS,IRECV_START,IRECV_END)
    ENDIF
  ENDDO
  CALL GSTATS(1114,1)

ELSE ! LIMP_NOOLAP

  LLDONE=.FALSE.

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
             & KTAG=MTAGMS,CDSTRING='TRMTOS:')
          ENDIF
        ENDIF
      ENDDO

    ENDIF

    DO JROCB=1,NPRTRV-1
      JR=JROCB

! Check if we have data to send

      IF(ISENDTOT(JR)-ISENT(JR) > 0 )THEN

!*      Copy data to be sent into communication buffer

        ISENDSET=MYSENDSET(NPRTRV,MYSETV,JR)
        CALL SET2PE(ISEND,0,0,MYSETW,ISENDSET)

        ZCOMBUFS(-1,JR)=ISEND_START(JR)
        IPOS=0
        ISPNUM=0
        JS=0
  
        CALL MTOS_PACK(JR,ISENDSET,IPOS,ISPNUM)

        IF (IPOS > 0) THEN
            IF (IPOS > ICOMBFLEN) CALL ABOR1(&
             &' TRMTOS: MESSAGE LONGER THAN BUFFER')

          ZCOMBUFS(0,JR)=ISPNUM
          ISEND_START(JR)=ISPNUM+1

          IF(LIMP) THEN
            JS=JS+1
            CALL MPL_SEND(ZCOMBUFS(-1:IPOS,JR),KDEST=NPRCIDS(ISEND), &
             & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JS), &
                         KTAG=MTAGMS,CDSTRING='TRMTOS:' )
          ELSE
            CALL MPL_SEND(ZCOMBUFS(-1:IPOS,JR),KDEST=NPRCIDS(ISEND), &
                         KTAG=MTAGMS,CDSTRING='TRMTOS:' )
          ENDIF
          ISENT(JR) = ISENT(JR) + IPOS
          IF(ISENDTOT(JR)-ISENT(JR) > 0 )THEN
            LLDONE = .FALSE.
          ENDIF
        ENDIF

      ENDIF

      IF( IRECVTOT(JR)-IRCVD(JR) > 0 )THEN

!  Receive message

        IRECVSET=MYRECVSET(NPRTRN,MYSETN,JR)
        CALL SET2PE(IRECV,0,0,MYSETM,IRECVSET)
        ILRECV(JROCB)=0
        IF (IPTRSV(MYSETN) < IPTRSV(MYSETN+1)) THEN

!*          receive message (if not empty)

          IF(LIMP) THEN
            CALL MPL_WAIT(ZCOMBUFR(:,JR),KREQUEST=IRECVREQ(JR), &
             &    KCOUNT=ILRECV(JROCB),CDSTRING='TRMTOS: LIMP WAITS ')
          ELSE
            CALL MPL_RECV(ZCOMBUFR(:,JR),KSOURCE=NPRCIDS(IRECV),&
             &    KTAG=MTAGMS,KOUNT=ILRECV(JROCB),CDSTRING='TRMTOS:')
          ENDIF

!*          copy data from buffer global vertical arrays

          IRECV_START=ZCOMBUFR(-1,JR)
          IRECV_END  =ZCOMBUFR( 0,JR)
          IPOS=0

          CALL MTOS_UNPACK(JR,IRECVSET,IPOS,IRECV_START,IRECV_END)

          IRCVD(JR) = IRCVD(JR)+IPOS
          IF( IRECVTOT(JR)-IRCVD(JR) > 0 )THEN
            LLDONE = .FALSE.
          ENDIF

        ENDIF

      ENDIF

    ENDDO

    IF(LIMP)THEN
      IF(JS > 0) THEN
        CALL MPL_WAIT(ZCOMBUFS(:,JS),KREQUEST=ISENDREQ(1:JS), &
        & CDSTRING='TRMTOS: ERROR IN MPL_WAIT FOR SENDS')
      ENDIF
    ENDIF

  ENDDO
ENDIF

IF (ALLOCATED(ZCOMBUFS))DEALLOCATE(ZCOMBUFS)
IF (ALLOCATED(ZCOMBUFR))DEALLOCATE(ZCOMBUFR)

! Perform barrier synchronisation to guarantee all processors have
! completed communication

  IF( NPROC > 1 )THEN
    CALL MPL_BARRIER(CDSTRING='TRMTOS:')
  ENDIF

ENDIF

RETURN
CONTAINS

SUBROUTINE MTOS_PACK(JR,ISENDSET,IPOS,ISPNUM)  

INTEGER_M :: JR,ISENDSET,IPOS,ISPNUM
INTEGER_M :: JSP,JL

!         first pass must be able to complete all waves for this field
IF (NPSP == 1.AND.KTYPE /= 3) THEN
  IF (ISENT(JR) == 0) THEN
    DO JSP=IPTRSV(ISENDSET),IPTRSV(ISENDSET+1)-1
      IPOS=IPOS+1
      ZCOMBUFS(IPOS,JR)=PPSP(JSP)
    ENDDO
!             tell receiver that this message contains the extra field
    ZCOMBUFS(-1,JR)=0
    IBUFLEFT(JR)=IBUFLEFT(JR)-ISEND_TOTAL(JR)
  ENDIF
ENDIF

DO JSP=IPTRSV(ISENDSET),IPTRSV(ISENDSET+1)-1
  IF (.NOT.LIMP_NOOLAP.AND.(IBUFLEFT(JR) < IMINIMUM(JR))) EXIT
  ISPNUM=ISPNUM+1
  IF (ISPNUM >= ISEND_START(JR)) THEN

    DO JL=1,NFLEVL
      IF (KTYPE /= 2) THEN
        IF (KTYPE /= 4) THEN
          IPOS=IPOS+1
          ZCOMBUFS(IPOS,JR)=PPVOR(JL,JSP)
        ENDIF
        IPOS=IPOS+1
        ZCOMBUFS(IPOS,JR)=PPDIV(JL,JSP)
        IPOS=IPOS+1
        ZCOMBUFS(IPOS,JR)=PPT(JL,JSP)
        IF (.NOT.LGPQ.AND.KTYPE /= 4) THEN
          IPOS=IPOS+1
          ZCOMBUFS(IPOS,JR)=PPQ(JL,JSP)
        ENDIF
        IF (LSPO3.AND.KTYPE /= 4) THEN
          IPOS=IPOS+1
          ZCOMBUFS(IPOS,JR)=PPO3(JL,JSP)
        ENDIF
      ELSE
        IPOS=IPOS+1
        ZCOMBUFS(IPOS,JR)=PPT(JL,JSP)
      ENDIF
    ENDDO
    IBUFLEFT(JR)=IBUFLEFT(JR)-IMINIMUM(JR)
  ENDIF
ENDDO
END SUBROUTINE MTOS_PACK

SUBROUTINE MTOS_UNPACK(JR,IRECVSET,IPOS,IRECV_START,IRECV_END)  

INTEGER_M :: JR,IRECVSET,IPOS,IRECV_START,IRECV_END
INTEGER_M :: JSP,JL

IF (IRECV_START == 0 ) THEN
!            buffer contains extra surface spectral field
  DO JSP=1,ISPEC2V
    IPOS=IPOS+1
    PSPSPG(JSP)=ZCOMBUFR(IPOS,JR)
  ENDDO
  IRECV_START = 1
ENDIF
DO JSP=IRECV_START,IRECV_END
   DO JL=NPTRLL(IRECVSET),NPTRLL(IRECVSET+1)-1
     IF (KTYPE /= 2) THEN
       IF (KTYPE /= 4) THEN
         IPOS=IPOS+1
         PSPVORG(JL,JSP)=ZCOMBUFR(IPOS,JR)
       ENDIF
       IPOS=IPOS+1
       PSPDIVG(JL,JSP)=ZCOMBUFR(IPOS,JR)
       IPOS=IPOS+1
       PSPTG(JL,JSP)=ZCOMBUFR(IPOS,JR)
       IF (.NOT.LGPQ.AND.KTYPE /= 4) THEN
         IPOS=IPOS+1
         PSPQG(JL,JSP)=ZCOMBUFR(IPOS,JR)
       ENDIF
       IF (LSPO3.AND.KTYPE /= 4) THEN
         IPOS=IPOS+1
         PSPO3G(JL,JSP)=ZCOMBUFR(IPOS,JR)
       ENDIF
     ELSE
       IPOS=IPOS+1
       PSPTG(JL,JSP)=ZCOMBUFR(IPOS,JR)
     ENDIF
   ENDDO
 ENDDO

IF (ILRECV(JR) /= IPOS+IHEAD) THEN
  WRITE(NULOUT,*) MYSETN,' receiving ',ILRECV(JR),'expected',IPOS
  CALL ABOR1('TRMTOS: RECEIVED MESSAGE NOT CORRECT LENGTH')
ENDIF
END SUBROUTINE MTOS_UNPACK
END SUBROUTINE TRMTOS
