SUBROUTINE TRMTOS(&
 & PSPVOR,PSPDIV,PSPT,PSPSPD,PSPSVD,PSPSVDAUX,PSPGFL,PSPSP, &
 & PSPVORG,PSPDIVG,PSPTG,PSPSPDG,PSPSVDG,PSPSVDAUXG,PSPGFLG,PSPSPG, &
 & LDFULLM)  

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

!        Explicit arguments :
!        --------------------
!          PSPVOR     -  distributed vorticity
!          PSPDIV     -  distributed divergence
!          PSPT       -  distributed temperature
!          PSPSPD     -  distributed NH pressure departure variable
!          PSPSVD     -  distributed NH vertical divergence variable
!          PSPSVDAUX  -  distributed aux NH vertical divergence variable
!          PSPGFL     -  distributed spectral GFL
!          PSPSP      -  distributed surface pressure
!          PSPVORG    -  vorticity columns
!          PSPDIVG    -  divergence columns
!          PSPTG      -  temperature columns
!          PSPSPDG    -  NH pressure departure variable columns
!          PSPSVDG    -  NH vertical divergence variable columns
!          PSPSVDAUXG -  aux NH vertical divergence variable columns
!          PSPGFLG    -  GFL columns
!          PSPSPG     -  surface pressure
!          LDFULLM    -  .T. if full m-columns are used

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        K. Yessad  : 08-Feb-2005 NH variables + cleaning
!        L. Isaksen : 04-09-01 Optional arguments, more flexible
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMGSTATS, ONLY : LBARRIER_STATS

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG
USE YOMCT0   , ONLY : LNHDYN   ,NPROC    ,NPRTRV   ,NPRTRN   ,NPRTRW
USE YOMDYNA  , ONLY : NVDVAR
USE YOMMP    , ONLY : NPRCIDS  ,NPTRSV   ,NCOMBFLEN, &
 & MYSETV   ,MYSETN   ,NPTRSVF  ,NPTRLL   ,&
 & NPSURF   ,NPSP     ,NSPEC2V  ,NSPEC2VF ,&
 & MYSETW   ,MYSETM   ,LIMP     ,LIMP_NOOLAP
USE YOMTAG   , ONLY : MTAGMS
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,OPTIONAL, INTENT(IN)    :: PSPVOR(:,:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(IN)    :: PSPDIV(:,:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(IN)    :: PSPT(:,:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(IN)    :: PSPSPD(:,:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(IN)    :: PSPSVD(:,:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(IN)    :: PSPSVDAUX(:,:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(IN)    :: PSPGFL(:,:,:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(IN)    :: PSPSP(:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(OUT)   :: PSPVORG(:,:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(OUT)   :: PSPDIVG(:,:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(OUT)   :: PSPTG(:,:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(OUT)   :: PSPSPDG(:,:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(OUT)   :: PSPSVDG(:,:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(OUT)   :: PSPSVDAUXG(:,:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(INOUT) :: PSPGFLG(:,:,:) 
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(OUT)   :: PSPSPG(:) 
LOGICAL           ,OPTIONAL, INTENT(IN)    :: LDFULLM 

!     ------------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE :: ZCOMBUFS(:,:),ZCOMBUFR(:,:)
INTEGER(KIND=JPIM) :: IPTRSV(NPRTRV+1)
INTEGER(KIND=JPIM) :: ISENT    (NPRTRV-1)
INTEGER(KIND=JPIM) :: IRCVD    (NPRTRV-1)
INTEGER(KIND=JPIM) :: ISENDTOT (NPRTRV-1)
INTEGER(KIND=JPIM) :: IRECVTOT (NPRTRV-1)
INTEGER(KIND=JPIM) :: ISENDREQ (NPRTRV-1)
INTEGER(KIND=JPIM) :: IRECVREQ (NPRTRV-1)
INTEGER(KIND=JPIM) :: ISEND_START (NPRTRV-1)
INTEGER(KIND=JPIM) :: ISEND_TOTAL (NPRTRV-1)
INTEGER(KIND=JPIM) :: IBUFLEFT (NPRTRV-1)
INTEGER(KIND=JPIM) :: IRECV_START
INTEGER(KIND=JPIM) :: IRECV_END

LOGICAL :: LLDONE, LLFULLM
LOGICAL :: LLVOR, LLDIV, LLT, LLSPD, LLSVD, LLSVDAUX, LLGFL, LLSP
INTEGER(KIND=JPIM) :: ILRECV(NPRTRV-1), IPOS, IRECV, IRECVSET,&
 & ISEND, ISENDSET, ISP, ISPEC2V, ISPECMIN, IVERLL, JL, &
 & JROCB, JR, JVERSP, ILEV, IISP, IBUFLENR, IBUFLENS, &
 & JS,    IPROCS_COMM_MAX, ICOMBFLEN, IHEAD, ISPNUM
INTEGER(KIND=JPIM) :: IMINIMUM (NPRTRV-1), JPOS(NPRTRV-1)
INTEGER(KIND=JPIM) :: ISENDCOUNT,IRECVCOUNT,J,INSEND,INRECV
INTEGER(KIND=JPIM) :: JSEND(NPRTRV-1),JRECV(NPRTRV-1)

INTEGER(KIND=JPIM) :: MYSENDSET,MYRECVSET,INUMSPFLDS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "set2pe.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TRMTOS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF(LBARRIER_STATS)THEN
  CALL GSTATS(765,0)
  CALL MPL_BARRIER(CDSTRING='TRMTOS:')
  CALL GSTATS(765,1)
ENDIF

IF(PRESENT(PSPVOR)) THEN
  IF(PRESENT(PSPVORG)) THEN
    LLVOR=.TRUE.
  ELSE
    CALL ABOR1('TRMTOS: PSPVOR PRESENT BUT PSPVORG MISSING')  
  ENDIF
ELSE
  LLVOR=.FALSE.
ENDIF
IF(PRESENT(PSPDIV)) THEN
  IF(PRESENT(PSPDIVG)) THEN
    LLDIV=.TRUE.
  ELSE
    CALL ABOR1('TRMTOS: PSPDIV PRESENT BUT PSPDIVG MISSING')  
  ENDIF
ELSE
  LLDIV=.FALSE.
ENDIF
IF(PRESENT(PSPT)) THEN
  IF(PRESENT(PSPTG)) THEN
    LLT=.TRUE.
  ELSE
    CALL ABOR1('TRMTOS: PSPT PRESENT BUT PSPTG MISSING')  
  ENDIF
ELSE
  LLT=.FALSE.
ENDIF

! * For NH variables 'SPD' and 'SVD' we keep this test inside TRMTOS
!   to allow to call TRMTOS with these optional arguments even in the
!   hydrostatic model (that avoids to duplicate all the CALL TRMTOS according
!   to the value of LNHDYN in the callers).
IF (LNHDYN) THEN
  IF(PRESENT(PSPSPD)) THEN
    IF(PRESENT(PSPSPDG)) THEN
      LLSPD=.TRUE.
    ELSE
      CALL ABOR1('TRMTOS: PSPSPD PRESENT BUT PSPSPDG MISSING')  
    ENDIF
  ELSE
    LLSPD=.FALSE.
  ENDIF
  IF(PRESENT(PSPSVD)) THEN
    IF(PRESENT(PSPSVDG)) THEN
      LLSVD=.TRUE.
    ELSE
      CALL ABOR1('TRMTOS: PSPSVD PRESENT BUT PSPSVDG MISSING')  
    ENDIF
  ELSE
    LLSVD=.FALSE.
  ENDIF
ELSE
  LLSPD=.FALSE.
  LLSVD=.FALSE.
ENDIF

! * For the NH variable 'SVDAUX' we keep this test inside TRMTOS
!   to allow to call TRMTOS with these optional arguments even in the
!   hydrostatic model (that avoids to duplicate all the CALL TRMTOS according
!   to the value of "LNHDYN.AND.(NVDVAR==4)" in the callers).
IF (LNHDYN.AND.(NVDVAR==4)) THEN
  IF(PRESENT(PSPSVDAUX)) THEN
    IF(PRESENT(PSPSVDAUXG)) THEN
      LLSVDAUX=.TRUE.
    ELSE
      CALL ABOR1('TRMTOS: PSPSVDAUX PRESENT BUT PSPSVDAUXG MISSING')  
    ENDIF
  ELSE
    LLSVDAUX=.FALSE.
  ENDIF
ELSE
  LLSVDAUX=.FALSE.
ENDIF

IF(PRESENT(PSPGFL)) THEN
  INUMSPFLDS=UBOUND(PSPGFL,3)
  IF (INUMSPFLDS>0) THEN
    LLGFL=.TRUE.
    IF(PRESENT(PSPGFLG)) THEN
      IF (UBOUND(PSPGFLG,3) /= INUMSPFLDS ) &
       & CALL ABOR1('TRMTOS: PSPGFLG AND PSPGFL NOT SAME NUMBER OF SP FIELDS')  
    ELSE
      CALL ABOR1('TRMTOS: PSPGFL PRESENT BUT PSPGFLG MISSING')  
    ENDIF
  ELSE
    LLGFL=.FALSE.
  ENDIF
ELSE
  LLGFL=.FALSE.
  INUMSPFLDS=HUGE(INUMSPFLDS)
ENDIF
IF(PRESENT(PSPSP)) THEN
  IF(PRESENT(PSPSPG)) THEN
    LLSP=.TRUE.
  ELSE
    CALL ABOR1('TRMTOS: PSPSP PRESENT BUT PSPSPG MISSING')  
  ENDIF
ELSE
  LLSP=.FALSE.
ENDIF

IF(PRESENT(LDFULLM)) THEN
  LLFULLM=LDFULLM
ELSE
  LLFULLM=.FALSE.
ENDIF

IF (NPRTRV == 1) THEN

  ! * If all PE's have all levels only a plain copy is necessary

  IF (LLVOR) PSPVORG(1:NFLEVG,:)   = PSPVOR(1:NFLEVG,:)
  IF (LLDIV) PSPDIVG(1:NFLEVG,:)   = PSPDIV(1:NFLEVG,:)
  IF (LLT)   PSPTG  (1:NFLEVG,:)   = PSPT  (1:NFLEVG,:)
  IF (LLSPD) PSPSPDG(1:NFLEVG,:)   = PSPSPD(1:NFLEVG,:)
  IF (LLSVD) PSPSVDG(1:NFLEVG,:)   = PSPSVD(1:NFLEVG,:)
  IF (LLSVDAUX) PSPSVDAUXG(1:NFLEVG,:)   = PSPSVDAUX(1:NFLEVG,:)
  IF (LLGFL) PSPGFLG(1:NFLEVG,:,:) = PSPGFL(1:NFLEVG,:,:)
  IF (NPSP ==1 .AND. LLSP)  PSPSPG(:) = PSPSP(:)

ELSE

  ! * message-passing is necessary

  CALL GSTATS(1112,0)
  IF (LLFULLM) THEN
    ISPEC2V=NSPEC2VF
    IPTRSV(:)=NPTRSVF(:)
  ELSE
    ISPEC2V=NSPEC2V
    IPTRSV(:)=NPTRSV(:)
  ENDIF

! * Transpose data used on local processor
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JVERSP,ISP,JL,IVERLL)
  DO JVERSP=1,ISPEC2V
    ISP=IPTRSV(MYSETV)-1+JVERSP
    DO JL=1,NFLEVL
      IVERLL=NPTRLL(MYSETV)-1+JL
      IF (LLVOR)  PSPVORG(IVERLL,JVERSP)   = PSPVOR(JL,ISP)
      IF (LLDIV)  PSPDIVG(IVERLL,JVERSP)   = PSPDIV(JL,ISP)
      IF (LLT)    PSPTG(IVERLL,JVERSP)     = PSPT  (JL,ISP)
      IF (LLSPD)  PSPSPDG(IVERLL,JVERSP)   = PSPSPD(JL,ISP)
      IF (LLSVD)  PSPSVDG(IVERLL,JVERSP)   = PSPSVD(JL,ISP)
      IF (LLSVDAUX) PSPSVDAUXG(IVERLL,JVERSP) = PSPSVDAUX(JL,ISP)
      IF (LLGFL)  PSPGFLG(IVERLL,JVERSP,:) = PSPGFL(JL,ISP,:)
    ENDDO
    IF (NPSP ==1.AND.LLSP)  PSPSPG(JVERSP)=PSPSP(ISP)
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1112,1)

  ! * set up tables

  IBUFLENR=0
  IBUFLENS=0
  ISPECMIN=0
  DO JROCB=1,NPRTRV-1
    JR=JROCB
    ISENDSET=MYSENDSET(NPRTRV,MYSETV,JR)
    IRECVSET=MYRECVSET(NPRTRN,MYSETN,JR)
    IPOS=0
    IF (LLVOR) IPOS=IPOS+1
    IF (LLDIV) IPOS=IPOS+1
    IF (LLT)   IPOS=IPOS+1
    IF (LLSPD) IPOS=IPOS+1
    IF (LLSVD) IPOS=IPOS+1
    IF (LLSVDAUX) IPOS=IPOS+1
    IF (LLGFL) IPOS=IPOS+INUMSPFLDS
    IF (NPSP ==1 .AND. LLSP) THEN
      ILEV=1
    ELSE
      ILEV=0
    ENDIF
    IF (NPSURF(IRECVSET) == 1.AND. LLSP) THEN
      IISP=1
    ELSE
      IISP=0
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
  ! * buffer must be able to hold at least one spectral field (NPSP=1)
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
    if (LNHDYN .AND. IPOS > MIN(IRECVCOUNT,ISENDCOUNT)) THEN
      write(nulout,*) ' trmtos: IPOS > MIN(IRECVCOUNT,ISENDCOUNT) '
      write(nulout,*) ' IPOS=',IPOS,'  ISENDCOUNT=',ISENDCOUNT,'  IRECVCOUNT=',IRECVCOUNT
      call flush(nulout)
    endif
  ELSE
    IF (IBUFLENR > 0) ALLOCATE(ZCOMBUFR(-1:ICOMBFLEN,NPRTRV-1))
    IF (IBUFLENS > 0) ALLOCATE(ZCOMBUFS(-1:ICOMBFLEN,NPRTRV-1))
    if (LNHDYN .AND. IPOS > ICOMBFLEN) THEN
      write(nulout,*) ' trmtos: IPOS > ICOMBFLEN '
      write(nulout,*) ' IPOS=',IPOS,'  ICOMBFLEN=',ICOMBFLEN
      call flush(nulout)
    endif
  ENDIF

  IHEAD=2

  IF(LIMP_NOOLAP)THEN

    ! * Pack loop .................................................

    CALL GSTATS(1113,0)
    JPOS=0
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J,JR,ISENDSET,IPOS,ISPNUM)  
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
!$OMP END PARALLEL DO
    CALL GSTATS(1113,1) 

    ! * Send/Recv loop .................................................
    CALL GSTATS(508,0)
    DO JR=1,NPRTRV-1
      ! Send/Recv loop .................................................
      IPOS=JPOS(JR)
      IF (IPOS > 0) THEN
        ISENDSET=MYSENDSET(NPRTRV,MYSETV,JR)
        CALL SET2PE(ISEND,0,0,MYSETW,ISENDSET)
        CALL MPL_SEND(ZCOMBUFS(-1:IPOS,JR),KDEST=NPRCIDS(ISEND), &
         & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JR), &
         & KTAG=MTAGMS,CDSTRING='TRMTOS:' )  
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

    ! * Unpack loop .................................................

    CALL GSTATS(1114,0)
!$OMP PARALLEL DO SCHEDULE(STATIC)&
!$OMP&PRIVATE(J,JR,IRECVSET,IPOS,IRECV_START,IRECV_END)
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
!$OMP END PARALLEL DO
    CALL GSTATS(1114,1)

  ELSE ! LIMP_NOOLAP

    LLDONE=.FALSE.

    DO WHILE( .NOT.LLDONE )

      LLDONE=.TRUE.
      IBUFLEFT(:)=ICOMBFLEN

      ! * For immediate send/recv, post receives first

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

        ! * Check if we have data to send

        IF(ISENDTOT(JR)-ISENT(JR) > 0 )THEN

          ! * Copy data to be sent into communication buffer

          ISENDSET=MYSENDSET(NPRTRV,MYSETV,JR)
          CALL SET2PE(ISEND,0,0,MYSETW,ISENDSET)

          ZCOMBUFS(-1,JR)=ISEND_START(JR)
          IPOS=0
          ISPNUM=0
          JS=0
  
          CALL MTOS_PACK(JR,ISENDSET,IPOS,ISPNUM)

          IF (IPOS > 0) THEN
            IF (IPOS > ICOMBFLEN) CALL ABOR1(&
             & ' TRMTOS: MESSAGE LONGER THAN BUFFER')  

            ZCOMBUFS(0,JR)=ISPNUM
            ISEND_START(JR)=ISPNUM+1

            IF(LIMP) THEN
              JS=JS+1
              CALL MPL_SEND(ZCOMBUFS(-1:IPOS,JR),KDEST=NPRCIDS(ISEND), &
               & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JS), &
               & KTAG=MTAGMS,CDSTRING='TRMTOS:' )  
            ELSE
              CALL MPL_SEND(ZCOMBUFS(-1:IPOS,JR),KDEST=NPRCIDS(ISEND), &
               & KTAG=MTAGMS,CDSTRING='TRMTOS:' )  
            ENDIF
            ISENT(JR) = ISENT(JR) + IPOS
            IF(ISENDTOT(JR)-ISENT(JR) > 0 )THEN
              LLDONE = .FALSE.
            ENDIF
          ENDIF

        ENDIF

        IF( IRECVTOT(JR)-IRCVD(JR) > 0 )THEN

          ! * Receive message

          IRECVSET=MYRECVSET(NPRTRN,MYSETN,JR)
          CALL SET2PE(IRECV,0,0,MYSETM,IRECVSET)
          ILRECV(JROCB)=0
          IF (IPTRSV(MYSETN) < IPTRSV(MYSETN+1)) THEN

            ! * receive message (if not empty)

            IF(LIMP) THEN
              CALL MPL_WAIT(ZCOMBUFR(:,JR),KREQUEST=IRECVREQ(JR), &
               & KOUNT=ILRECV(JROCB),CDSTRING='TRMTOS: LIMP WAITS ')  
            ELSE
              CALL MPL_RECV(ZCOMBUFR(:,JR),KSOURCE=NPRCIDS(IRECV),&
               & KTAG=MTAGMS,KOUNT=ILRECV(JROCB),CDSTRING='TRMTOS:')  
            ENDIF

            ! * copy data from buffer global vertical arrays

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

  ! * Perform barrier synchronisation to guarantee all processors have
  !   completed communication

  IF( NPROC > 1 )THEN
    CALL GSTATS(701,0)
    CALL MPL_BARRIER(CDSTRING='TRMTOS:')
    CALL GSTATS(701,1)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TRMTOS',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

CONTAINS

SUBROUTINE MTOS_PACK(KJR,KSENDSET,KPOS,KSPNUM)

INTEGER(KIND=JPIM),INTENT(IN)    :: KJR
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENDSET
INTEGER(KIND=JPIM),INTENT(INOUT) :: KPOS
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSPNUM

INTEGER(KIND=JPIM) :: JSP,JL,JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TRMTOS:MTOS_PACK',0,ZHOOK_HANDLE)

! * first pass must be able to complete all waves for this field
IF (NPSP == 1.AND.LLSP) THEN
  IF (ISENT(KJR) == 0) THEN
    DO JSP=IPTRSV(KSENDSET),IPTRSV(KSENDSET+1)-1
      KPOS=KPOS+1
      ZCOMBUFS(KPOS,KJR)=PSPSP(JSP)
    ENDDO
    ! * tell receiver that this message contains the extra field
    ZCOMBUFS(-1,KJR)=0
    IBUFLEFT(KJR)=IBUFLEFT(KJR)-ISEND_TOTAL(KJR)
  ENDIF
ENDIF

DO JSP=IPTRSV(KSENDSET),IPTRSV(KSENDSET+1)-1
  IF (.NOT.LIMP_NOOLAP.AND.(IBUFLEFT(KJR) < IMINIMUM(KJR))) EXIT
  KSPNUM=KSPNUM+1
  IF (KSPNUM >= ISEND_START(KJR)) THEN

    DO JL=1,NFLEVL
      IF (LLVOR)  KPOS=KPOS+1
      IF (LLVOR)  ZCOMBUFS(KPOS,KJR)=PSPVOR(JL,JSP)
      IF (LLDIV)  KPOS=KPOS+1
      IF (LLDIV)  ZCOMBUFS(KPOS,KJR)=PSPDIV(JL,JSP)
      IF (LLT)    KPOS=KPOS+1
      IF (LLT)    ZCOMBUFS(KPOS,KJR)=PSPT(JL,JSP)
      IF (LLSPD)  KPOS=KPOS+1
      IF (LLSPD)  ZCOMBUFS(KPOS,KJR)=PSPSPD(JL,JSP)
      IF (LLSVD)  KPOS=KPOS+1
      IF (LLSVD)  ZCOMBUFS(KPOS,KJR)=PSPSVD(JL,JSP)
      IF (LLSVDAUX)  KPOS=KPOS+1
      IF (LLSVDAUX)  ZCOMBUFS(KPOS,KJR)=PSPSVDAUX(JL,JSP)
      IF (LLGFL) THEN
        DO JGFL=1,INUMSPFLDS
          KPOS=KPOS+1
          ZCOMBUFS(KPOS,KJR)=PSPGFL(JL,JSP,JGFL)
        ENDDO
      ENDIF
    ENDDO
    IBUFLEFT(KJR)=IBUFLEFT(KJR)-IMINIMUM(KJR)
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('TRMTOS:MTOS_PACK',1,ZHOOK_HANDLE)
END SUBROUTINE MTOS_PACK

!     ------------------------------------------------------------------

SUBROUTINE MTOS_UNPACK(KJR,KRECVSET,KPOS,KRECV_START,KRECV_END)

INTEGER(KIND=JPIM),INTENT(IN)    :: KJR
INTEGER(KIND=JPIM),INTENT(IN)    :: KRECVSET
INTEGER(KIND=JPIM),INTENT(INOUT) :: KPOS
INTEGER(KIND=JPIM),INTENT(INOUT) :: KRECV_START
INTEGER(KIND=JPIM),INTENT(IN)    :: KRECV_END

INTEGER(KIND=JPIM) :: JSP,JL,JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TRMTOS:MTOS_UNPACK',0,ZHOOK_HANDLE)

IF (KRECV_START == 0 ) THEN
  ! * buffer contains extra surface spectral field
  IF (LLSP) THEN
    DO JSP=1,ISPEC2V
      KPOS=KPOS+1
      PSPSPG(JSP)=ZCOMBUFR(KPOS,KJR)
    ENDDO
    KRECV_START = 1
  ENDIF
ENDIF
DO JSP=KRECV_START,KRECV_END
  DO JL=NPTRLL(KRECVSET),NPTRLL(KRECVSET+1)-1
    IF (LLVOR)  KPOS=KPOS+1
    IF (LLVOR)  PSPVORG(JL,JSP)=ZCOMBUFR(KPOS,KJR)
    IF (LLDIV)  KPOS=KPOS+1
    IF (LLDIV)  PSPDIVG(JL,JSP)=ZCOMBUFR(KPOS,KJR)
    IF (LLT)    KPOS=KPOS+1
    IF (LLT)    PSPTG(JL,JSP)  =ZCOMBUFR(KPOS,KJR)
    IF (LLSPD)  KPOS=KPOS+1
    IF (LLSPD)  PSPSPDG(JL,JSP)=ZCOMBUFR(KPOS,KJR)
    IF (LLSVD)  KPOS=KPOS+1
    IF (LLSVD)  PSPSVDG(JL,JSP)=ZCOMBUFR(KPOS,KJR)
    IF (LLSVDAUX)  KPOS=KPOS+1
    IF (LLSVDAUX)  PSPSVDAUXG(JL,JSP)=ZCOMBUFR(KPOS,KJR)
    IF (LLGFL) THEN
      DO JGFL=1,INUMSPFLDS
        KPOS=KPOS+1
        PSPGFLG(JL,JSP,JGFL)=ZCOMBUFR(KPOS,KJR)
      ENDDO
    ENDIF
  ENDDO
ENDDO

IF (ILRECV(KJR) /= KPOS+IHEAD) THEN
  WRITE(NULOUT,*) MYSETN,' receiving ',ILRECV(KJR),'expected',KPOS
  CALL ABOR1('TRMTOS: RECEIVED MESSAGE NOT CORRECT LENGTH')
ENDIF

IF (LHOOK) CALL DR_HOOK('TRMTOS:MTOS_UNPACK',1,ZHOOK_HANDLE)
END SUBROUTINE MTOS_UNPACK

!     ------------------------------------------------------------------

END SUBROUTINE TRMTOS
