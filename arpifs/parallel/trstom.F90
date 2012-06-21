SUBROUTINE TRSTOM(&
 & PSPVORG,PSPDIVG,PSPTG,PSPSPDG,PSPSVDG,PSPSVDAUXG,PSPGFLG,PSPSPG,&
 & PSPVOR,PSPDIV,PSPT,PSPSPD,PSPSVD,PSPSVDAUX,PSPGFL,PSPSP,&
 & KTYPE,LDFULLM,LDNEEDPS)  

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

!        Explicit arguments :
!        --------------------
!         PSPVORG     - vorticity columns
!         PSPDIVG     - divergence columns
!         PSPTG       - temperature columns
!         PSPSPDG     - NH pressure departure variable columns
!         PSPSVDG     - NH vertical divergence variable columns
!         PSPSVDAUXG  - aux NH vertical divergence variable columns
!         PSPGFLG     - GFL columns
!         PSPSPG      - surface pressure
!         PSPVOR      - distributed vorticity
!         PSPDIV      - distributed divergence
!         PSPT        - distributed temperature
!         PSPSPD      - distributed NH pressure departure variable
!         PSPSVD      - distributed NH vertical divergence variable
!         PSPSVDAUX   - distributed aux NH vertical divergence variable
!         PSPGFL      - distributed humidity
!         PSPSP       - distributed surface pressure
!         KTYPE       - 1=transpose all fields
!                       2=transpose T and Ps
!                       3=do NOT transpose Ps
!                       4=transpose only Div, T and Ps (hyd)
!                         transpose only Div, T, SPD, SVD and Ps (NH)
!         LDFULLM     - .T. if full m-columns are used
!         LDNEEDPS    - .T. if all PE's recv Ps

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
!        D.Salmond  : 01-11-23 LIMP_NOOLAP Option for non-overlapping message
!                             passing and buffer packing
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        K. Yessad  : 08-Feb-2005 NH variables + cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMGSTATS, ONLY : LBARRIER_STATS

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG
USE YOMCT0   , ONLY : LNHDYN   ,NPROC    ,NPRTRN,  NPRTRV,  NPRTRW
USE YOMDYNA  , ONLY : NVDVAR
USE YOMMP    , ONLY : NPRCIDS  ,NPTRSV   ,NCOMBFLEN,   &
 & NPTRSVF  ,NUMLL    ,NPTRLL   ,&
 & NPSURF   ,NPSP     ,MYSETV    ,MYSETN    ,&
 & NSPEC2V   ,NSPEC2VF,MYSETW    ,MYSETM   ,&
 & LIMP      ,LIMP_NOOLAP  
USE YOMTAG   , ONLY : MTAGSM
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : YGFL
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPVORG(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDIVG(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPTG(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPSPDG(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPSVDG(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPSVDAUXG(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPGFLG(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPSPG(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPVOR(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPDIV(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPT(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSPD(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSVD(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSVDAUX(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPGFL(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSP(:) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPE 
LOGICAL           ,INTENT(IN)    :: LDFULLM 
LOGICAL           ,INTENT(IN)    :: LDNEEDPS 

!     ------------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE :: ZCOMBUFS(:,:),ZCOMBUFR(:,:)
INTEGER(KIND=JPIM) :: IPTRSV(NPRTRN+1)
INTEGER(KIND=JPIM) :: ISENT    (NPRTRV-1)
INTEGER(KIND=JPIM) :: IRCVD    (NPRTRV-1)
INTEGER(KIND=JPIM) :: ISENDTOT (NPRTRV-1)
INTEGER(KIND=JPIM) :: IRECVTOT (NPRTRV-1)
INTEGER(KIND=JPIM) :: ISENDREQ (NPRTRV-1)
INTEGER(KIND=JPIM) :: IRECVREQ (NPRTRV-1)
INTEGER(KIND=JPIM) :: ISEND_START (NPRTRV-1)
INTEGER(KIND=JPIM) :: ISEND_LEVELS(NPRTRV-1)
INTEGER(KIND=JPIM) :: IBUFLEFT (NPRTRV-1)
INTEGER(KIND=JPIM) :: IMINIMUM (NPRTRV-1)
INTEGER(KIND=JPIM) :: IRECV_START
INTEGER(KIND=JPIM) :: IRECV_END

LOGICAL :: LLDONE

INTEGER(KIND=JPIM) :: ILRECV(NPRTRV-1), INSFREC, IPOS, IRECV, &
 & IRECVSET, ISEND, ISENDSET, ISP, ISPEC2V, ILEVMIN, &
 & IVERLL, JL, JR, JROCB, JVERSP, ILEV, IISP, &
 & IBUFLENR, IBUFLENS, &
 & IPROCS_COMM_MAX, ICOMBFLEN, IHEAD, ISPNUM
INTEGER(KIND=JPIM) :: JS, JPOS(NPRTRV-1)

LOGICAL :: LLRECV
INTEGER(KIND=JPIM) :: ISENDCOUNT,IRECVCOUNT,J,INSEND,INRECV
INTEGER(KIND=JPIM) :: JSEND(NPRTRV-1),JRECV(NPRTRV-1)

INTEGER(KIND=JPIM) :: MYSENDSET,MYRECVSET
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "set2pe.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TRSTOM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF(LBARRIER_STATS)THEN
  CALL GSTATS(766,0)
  CALL MPL_BARRIER(CDSTRING='TRSTOM:')
  CALL GSTATS(766,1)
ENDIF

IF(KTYPE == 1) THEN
  IF (YGFL%NUMSPFLDS > 0) THEN
    IF (UBOUND(PSPGFL,3) < YGFL%NUMSPFLDS)&
     & CALL ABOR1('TRSTOM: PSPGFL TOO SMALL')  
    IF (UBOUND(PSPGFLG,3) < YGFL%NUMSPFLDS)&
     & CALL ABOR1('TRSTOM: PSPGFLG TOO SMALL')  
  ENDIF
ENDIF

IF (NPRTRN == 1) THEN

  ! * If all PE's have all levels only a plain copy is necessary

  IF (KTYPE /= 2) THEN
    IF (KTYPE /= 4) THEN
      PSPVOR(1:NFLEVG,:)=PSPVORG(1:NFLEVG,:)
    ENDIF
    PSPDIV(1:NFLEVG,:)=PSPDIVG(1:NFLEVG,:)
    PSPT(1:NFLEVG,:)=PSPTG(1:NFLEVG,:)
    IF(LNHDYN) PSPSPD(1:NFLEVG,:)=PSPSPDG(1:NFLEVG,:)
    IF(LNHDYN) PSPSVD(1:NFLEVG,:)=PSPSVDG(1:NFLEVG,:)
    IF(LNHDYN.AND. NVDVAR == 4) PSPSVDAUX(1:NFLEVG,:)=PSPSVDAUXG(1:NFLEVG,:)
    IF (YGFL%NUMSPFLDS>0 .AND. KTYPE /= 4) THEN
      PSPGFL(1:NFLEVG,:,:)=PSPGFLG(1:NFLEVG,:,:)
    ENDIF
  ELSE
    PSPT(1:NFLEVG,:)=PSPTG(1:NFLEVG,:)
  ENDIF
  IF (KTYPE /= 3.OR.LDNEEDPS) THEN
    PSPSP(:)=PSPSPG(:)
  ENDIF

ELSE

  ! * message-passing is necessary

  IF (LDFULLM) THEN
    ISPEC2V=NSPEC2VF
    IPTRSV(:)=NPTRSVF(:)
  ELSE
    ISPEC2V=NSPEC2V
    IPTRSV(:)=NPTRSV(:)
  ENDIF

  ! * Transpose data used on local processor

  CALL GSTATS(1109,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JVERSP,ISP,JL,IVERLL)
  DO JVERSP=1,ISPEC2V
    ISP=IPTRSV(MYSETN)-1+JVERSP
    DO JL=1,NFLEVL
      IVERLL=NPTRLL(MYSETN)-1+JL
      IF (KTYPE /= 2) THEN
        IF (KTYPE /= 4) THEN
          PSPVOR(JL,ISP)=PSPVORG(IVERLL,JVERSP)
        ENDIF
        PSPDIV(JL,ISP)=PSPDIVG(IVERLL,JVERSP)
        PSPT(JL,ISP)=PSPTG(IVERLL,JVERSP)
        IF(LNHDYN) PSPSPD(JL,ISP)=PSPSPDG(IVERLL,JVERSP)
        IF(LNHDYN) PSPSVD(JL,ISP)=PSPSVDG(IVERLL,JVERSP)
        IF(LNHDYN.AND. NVDVAR == 4) PSPSVDAUX(JL,ISP)=PSPSVDAUXG(IVERLL,JVERSP)
        IF (YGFL%NUMSPFLDS>0.AND.KTYPE /= 4) THEN
          PSPGFL(JL,ISP,:)=PSPGFLG(IVERLL,JVERSP,:)
        ENDIF
      ELSE
        PSPT(JL,ISP)=PSPTG(IVERLL,JVERSP)
      ENDIF
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1109,1)

  IF ((NPSP == 1.AND.KTYPE /= 3).OR.LDNEEDPS) THEN
    DO JVERSP=1,ISPEC2V
      ISP=IPTRSV(MYSETN)-1+JVERSP
      PSPSP(ISP)=PSPSPG(JVERSP)
    ENDDO
  ENDIF

  ! * Set up tables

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
      IF (LNHDYN) IPOS=IPOS+2
      IF (LNHDYN .AND. NVDVAR == 4) IPOS=IPOS+1
      IF (KTYPE /= 4) THEN
        IPOS=IPOS+YGFL%NUMSPFLDS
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
    ! * number of levels for each wave
    ISEND_LEVELS(JR)=NPTRLL(ISENDSET+1)-NPTRLL(ISENDSET)
    ! * buffer must be able to contain at least a minimum of one wave:
    IMINIMUM(JR)=ISEND_LEVELS(JR)*IPOS
    IBUFLEFT(JR)=0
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
  ! * buffer must be able to hold at least one spectral field (NPSP=1)
  IF( ICOMBFLEN < ILEVMIN ) CALL ABOR1(' TRSTOM: NCOMBFLEN TOO SMALL')
  ! * determine number of waves which will fit into one message buffer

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
    IF (IBUFLENR > 0) ALLOCATE (ZCOMBUFR(-1:IRECVCOUNT,NPRTRV-1))
    IF (IBUFLENS > 0) ALLOCATE (ZCOMBUFS(-1:ISENDCOUNT,NPRTRV-1))
    if (LNHDYN.AND. IPOS > MIN(IRECVCOUNT,ISENDCOUNT)) THEN
      write(nulout,*) ' trstom: IPOS > MIN(IRECVCOUNT,ISENDCOUNT) '
      write(nulout,*) ' IPOS=',IPOS,'  ISENDCOUNT=',ISENDCOUNT,'  IRECVCOUNT=',IRECVCOUNT
      call flush(nulout)
    endif
  ELSE
    IF (IBUFLENR > 0) ALLOCATE(ZCOMBUFR(-1:ICOMBFLEN,NPRTRV-1))
    IF (IBUFLENS > 0) ALLOCATE(ZCOMBUFS(-1:ICOMBFLEN,NPRTRV-1))
    if (LNHDYN.AND. IPOS > ICOMBFLEN) THEN
      write(nulout,*) ' trstom: IPOS > ICOMBFLEN '
      write(nulout,*) ' IPOS=',IPOS,'  ICOMBFLEN=',ICOMBFLEN
      call flush(nulout)
    endif
  ENDIF

  IHEAD=2

  LLDONE=.FALSE.

  ! * Communicate with other processors

  IF(LIMP_NOOLAP)THEN

    ! * Pack loop .................................................

    CALL GSTATS(1110,0)
    JPOS=0
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J,JR,ISENDSET,IPOS,ISPNUM)
    DO J=1,INSEND
      JR=JSEND(J)
      ISENDSET=MYSENDSET(NPRTRN,MYSETN,JR)
      ZCOMBUFS(-1,JR)=ISEND_START(JR)
      IPOS=0
      ISPNUM=0
      CALL STOM_PACK(JR,ISENDSET,IPOS,ISPNUM)
      ZCOMBUFS(0,JR)=ISPNUM
      JPOS(JR)=IPOS
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1110,1)

    ! * Send/Recv loop .................................................

    CALL GSTATS(507,0)
    DO JR=1,NPRTRN-1
      IPOS=JPOS(JR)
      IF(IPOS > 0)THEN
        ISENDSET=MYSENDSET(NPRTRN,MYSETN,JR)
        CALL SET2PE(ISEND,0,0,MYSETM,ISENDSET)
        CALL MPL_SEND(ZCOMBUFS(-1:IPOS,JR),KDEST=NPRCIDS(ISEND), &
         & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JR), &
         & KTAG=MTAGSM,CDSTRING='TRSTOM:')  
      ENDIF

      IF (IRECVTOT(JR) > 0 )THEN
        IRECVSET=MYRECVSET(NPRTRV,MYSETV,JR)
        CALL SET2PE(IRECV,0,0,MYSETW,IRECVSET)
        ILRECV(JR)=0
        INSFREC=IPTRSV(IRECVSET+1)-IPTRSV(IRECVSET)
        LLRECV=NUMLL(MYSETV) > 0.OR.((NPSP == 1.AND.KTYPE /= 3).OR.LDNEEDPS)
        IF (LLRECV.AND.INSFREC > 0) THEN
          CALL MPL_RECV(ZCOMBUFR(:,JR),KSOURCE=NPRCIDS(IRECV),&
           & KMP_TYPE=JP_BLOCKING_STANDARD,KOUNT=ILRECV(JR), &
           & KTAG=MTAGSM,CDSTRING='TRSTOM:')  
        ENDIF
      ENDIF
      IF(IPOS > 0)THEN
        CALL MPL_WAIT(ZCOMBUFS(1:IPOS,JR),KREQUEST=ISENDREQ(JR), &
         & CDSTRING='TRSTOM: WAIT FOR SENDS')  
      ENDIF
    ENDDO
    CALL GSTATS(507,1)

    ! * Unpack loop .................................................

    CALL GSTATS(1111,0)
!$OMP PARALLEL DO SCHEDULE(STATIC)&
!$OMP&PRIVATE(J,JR,IRECVSET,IPOS,IRECV_START,IRECV_END,ISPNUM)
    DO J=1,INRECV
      JR=JRECV(J)
      IRECVSET=MYRECVSET(NPRTRV,MYSETV,JR)
      IRECV_START=ZCOMBUFR(-1,JR)
      IRECV_END  =ZCOMBUFR( 0,JR)
      IPOS=0
      ISPNUM=0
      CALL STOM_UNPACK(JR,IRECVSET,IPOS,IRECV_START,IRECV_END,ISPNUM)
      IF (ILRECV(JR) /= IPOS+IHEAD) THEN
        WRITE(NULOUT,*) MYSETV,'receiving',ILRECV(JR),'expected',IPOS
        CALL ABOR1('TRSTOM: RECEIVED MESSAGE NOT CORRECT LENGTH')
      ENDIF
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1111,1)

  ELSE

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
               & KTAG=MTAGSM,CDSTRING='TRSTOM:')  
            ENDIF
          ENDIF
        ENDDO

      ENDIF

      JS=0
      DO JROCB=1,NPRTRN-1
        JR=JROCB

        ! * Check if we have data to send

        IF(ISENDTOT(JR)-ISENT(JR) > 0 )THEN

          ! * copy data to be sent into ZCOMBUFS

          ISENDSET=MYSENDSET(NPRTRN,MYSETN,JR)
          CALL SET2PE(ISEND,0,0,MYSETM,ISENDSET)
          ZCOMBUFS(-1,JR)=ISEND_START(JR)
          IPOS=0
          ISPNUM=0

          CALL STOM_PACK(JR,ISENDSET,IPOS,ISPNUM)

          IF (IPOS > 0) THEN
            IF (IPOS > ICOMBFLEN)  CALL ABOR1(&
             & ' TRSTOM: MESSAGE LONGER THAN BUFFER')  

            ZCOMBUFS(0,JR)=ISPNUM
            ISEND_START(JR)=ISPNUM+1
            IF(LIMP) THEN
              JS=JS+1
              CALL MPL_SEND(ZCOMBUFS(-1:IPOS,JR),KDEST=NPRCIDS(ISEND), &
               & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JS), &
               & KTAG=MTAGSM,CDSTRING='TRSTOM:')  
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

          IRECVSET=MYRECVSET(NPRTRV,MYSETV,JR)
          CALL SET2PE(IRECV,0,0,MYSETW,IRECVSET)
          ILRECV(JR)=0
          INSFREC=IPTRSV(IRECVSET+1)-IPTRSV(IRECVSET)
          LLRECV=NUMLL(MYSETV) > 0.OR.((NPSP == 1.AND.KTYPE /= 3).OR.LDNEEDPS)
          IF (LLRECV.AND.INSFREC > 0) THEN

            ! * receive message (if not empty)

            IF(LIMP) THEN
              CALL MPL_WAIT(ZCOMBUFR(:,JR),KREQUEST=IRECVREQ(JR), &
               & KCOUNT=ILRECV(JR),CDSTRING='TRSTOM: LIMP WAITS ')  
            ELSE
              CALL MPL_RECV(ZCOMBUFR(:,JR),KSOURCE=NPRCIDS(IRECV),&
               & KTAG=MTAGSM,KOUNT=ILRECV(JR),CDSTRING='TRSTOM:')  
            ENDIF

            ! * copy data from buffer to spectral arrays

            IRECV_START=ZCOMBUFR(-1,JR)
            IRECV_END  =ZCOMBUFR( 0,JR)
            IPOS=0
            ISPNUM=0

            CALL STOM_UNPACK(JR,IRECVSET,IPOS,IRECV_START,IRECV_END,ISPNUM)

            IF (ILRECV(JR) /= IPOS+IHEAD) THEN
              WRITE(NULOUT,*) MYSETV,'receiving',ILRECV(JR),'expected',IPOS
              CALL ABOR1('TRSTOM: RECEIVED MESSAGE NOT CORRECT LENGTH')
            ENDIF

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
           & CDSTRING='TRSTOM: ERROR IN MPL_WAIT FOR SENDS')  
        ENDIF
      ENDIF

    ENDDO
  ENDIF

  IF(ALLOCATED(ZCOMBUFS))DEALLOCATE(ZCOMBUFS)
  IF(ALLOCATED(ZCOMBUFR))DEALLOCATE(ZCOMBUFR)

  ! * Perform barrier synchronisation to guarantee all processors have
  !   completed communication

  IF( NPROC > 1 )THEN
    CALL GSTATS(703,0)
    CALL MPL_BARRIER(CDSTRING='TRSTOM:')
    CALL GSTATS(703,1)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TRSTOM',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

CONTAINS

SUBROUTINE STOM_PACK(KJR,KSENDSET,KPOS,KSPNUM)

INTEGER(KIND=JPIM),INTENT(IN)    :: KJR
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENDSET
INTEGER(KIND=JPIM),INTENT(INOUT) :: KPOS
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSPNUM

INTEGER(KIND=JPIM) :: JSP,JL,JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TRSTOM:STOM_PACK',0,ZHOOK_HANDLE)

IF ((NPSURF(KSENDSET) == 1.AND.KTYPE /= 3).OR.LDNEEDPS) THEN
  IF (ISENT(KJR) == 0) THEN
    DO JSP=1,ISPEC2V
      KPOS=KPOS+1
      ZCOMBUFS(KPOS,KJR)=PSPSPG(JSP)
    ENDDO
    ! * tell receiver that this message contains the extra field
    ZCOMBUFS(-1,KJR)=0
    IBUFLEFT(KJR)=IBUFLEFT(KJR)-ISPEC2V
  ENDIF
ENDIF

DO JSP=1,ISPEC2V
  IF (.NOT.LIMP_NOOLAP.AND.(IBUFLEFT(KJR) < IMINIMUM(KJR))) EXIT
  KSPNUM=KSPNUM+1
  IF (KSPNUM >= ISEND_START(KJR)) THEN

    DO JL=NPTRLL(KSENDSET),NPTRLL(KSENDSET+1)-1
      IF (KTYPE /= 2) THEN
        IF (KTYPE /= 4) THEN
          KPOS=KPOS+1
          ZCOMBUFS(KPOS,KJR)=PSPVORG(JL,JSP)
        ENDIF
        KPOS=KPOS+1
        ZCOMBUFS(KPOS,KJR)=PSPDIVG(JL,JSP)
        KPOS=KPOS+1
        ZCOMBUFS(KPOS,KJR)=PSPTG(JL,JSP)
        IF(LNHDYN) THEN
          KPOS=KPOS+1
          ZCOMBUFS(KPOS,KJR)=PSPSPDG(JL,JSP)
          KPOS=KPOS+1
          ZCOMBUFS(KPOS,KJR)=PSPSVDG(JL,JSP)
        ENDIF
        IF(LNHDYN.AND. NVDVAR == 4) THEN
          KPOS=KPOS+1
          ZCOMBUFS(KPOS,KJR)=PSPSVDAUXG(JL,JSP)
        ENDIF
        IF (KTYPE /= 4) THEN
          DO JGFL=1,YGFL%NUMSPFLDS
            KPOS=KPOS+1
            ZCOMBUFS(KPOS,KJR)=PSPGFLG(JL,JSP,JGFL)
          ENDDO
        ENDIF
      ELSE
        KPOS=KPOS+1
        ZCOMBUFS(KPOS,KJR)=PSPTG(JL,JSP)
      ENDIF
    ENDDO
    IBUFLEFT(KJR)=IBUFLEFT(KJR)-IMINIMUM(KJR)
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('TRSTOM:STOM_PACK',1,ZHOOK_HANDLE)
END SUBROUTINE STOM_PACK

!     ------------------------------------------------------------------

SUBROUTINE STOM_UNPACK(KJR,KRECVSET,KPOS,KRECV_START,KRECV_END,KSPNUM)

INTEGER(KIND=JPIM),INTENT(IN)    :: KJR
INTEGER(KIND=JPIM),INTENT(IN)    :: KRECVSET
INTEGER(KIND=JPIM),INTENT(INOUT) :: KPOS
INTEGER(KIND=JPIM),INTENT(INOUT) :: KRECV_START
INTEGER(KIND=JPIM),INTENT(IN)    :: KRECV_END
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSPNUM

INTEGER(KIND=JPIM) :: JSP,JL,JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TRSTOM:STOM_UNPACK',0,ZHOOK_HANDLE)

IF (KRECV_START == 0 ) THEN
  ! * buffer contains extra surface spectral field
  DO JSP=IPTRSV(KRECVSET),IPTRSV(KRECVSET+1)-1
    KPOS=KPOS+1
    PSPSP(JSP)=ZCOMBUFR(KPOS,KJR)
  ENDDO
  KRECV_START = 1
ENDIF

DO JSP=IPTRSV(KRECVSET),IPTRSV(KRECVSET+1)-1
  IF (KSPNUM == KRECV_END) EXIT
  KSPNUM=KSPNUM+1
  IF (KSPNUM >= KRECV_START) THEN

    DO JL=1,NFLEVL
      IF (KTYPE /= 2) THEN
        IF (KTYPE /= 4) THEN
          KPOS=KPOS+1
          PSPVOR(JL,JSP)=ZCOMBUFR(KPOS,KJR)
        ENDIF
        KPOS=KPOS+1
        PSPDIV(JL,JSP)=ZCOMBUFR(KPOS,KJR)
        KPOS=KPOS+1
        PSPT(JL,JSP)=ZCOMBUFR(KPOS,KJR)
        IF(LNHDYN) THEN
          KPOS=KPOS+1
          PSPSPD(JL,JSP)=ZCOMBUFR(KPOS,KJR)
          KPOS=KPOS+1
          PSPSVD(JL,JSP)=ZCOMBUFR(KPOS,KJR)
        ENDIF
        IF(LNHDYN.AND. NVDVAR == 4) THEN
          KPOS=KPOS+1
          PSPSVDAUX(JL,JSP)=ZCOMBUFR(KPOS,KJR)
        ENDIF
        IF (KTYPE /= 4) THEN
          DO JGFL=1,YGFL%NUMSPFLDS
            KPOS=KPOS+1
            PSPGFL(JL,JSP,JGFL)=ZCOMBUFR(KPOS,KJR)
          ENDDO
        ENDIF
      ELSE
        KPOS=KPOS+1
        PSPT(JL,JSP)=ZCOMBUFR(KPOS,KJR)
      ENDIF
    ENDDO
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('TRSTOM:STOM_UNPACK',1,ZHOOK_HANDLE)
END SUBROUTINE STOM_UNPACK

!     ------------------------------------------------------------------
END SUBROUTINE TRSTOM
