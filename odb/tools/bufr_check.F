      PROGRAM BUFRCHECK
!
!**** *BUFR*
!
!
!     PURPOSE.
!     --------
!         CHECKS UP BUFR MESSAGE. THE SIZES OF SECTION AND POSITION OF
!         7777 IS CHECKED
!
!
!**   INTERFACE.
!     ----------
!
!          NONE.
!
!     METHOD.
!     -------
!
!          NONE.
!
!
!     EXTERNALS.
!     ----------
!
!         CALL BUSEL
!         CALL BUFREX
!         CALL BUFREN
!         CALL BUPRS0
!         CALL BUPRS1
!         CALL BUPRS2
!         CALL BUPRS3
!         CALL BUPRT
!         CALL BUUKEY
!
!     REFERENCE.
!     ----------
!
!          NONE.
!
!     AUTHOR.
!     -------
!
!          M. DRAGOSAVAC    *ECMWF*       15/09/87.
!
!
!     MODIFICATIONS.
!     --------------
!
!          NONE.
!
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!      IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)
      IMPLICIT NONE
!
      INTEGER :: JSUP,JSEC0,JSEC1,JSEC2,JSEC3,JSEC4,JELEM,JSUBS,JBYTE
      INTEGER :: JCVAL,JBUFL,JBPW,JTAB,JCTAB,JCTST,JCTEXT,JWORK,JKEY
      INTEGER :: KBUFF,KBUFL,KLEN
      INTEGER :: II,IERR,IRET,IUNIT,J,N,NARG,NBYTPW,NVIND
      REAL(KIND=8) :: RVIND
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
      PARAMETER(JSUP =   9,JSEC0=   3,JSEC1= 40,JSEC2= 64 ,JSEC3=    4, &
     &          JSEC4=   2,JELEM=20000,JSUBS=400,JCVAL=150 ,JBUFL=20000,&
     &          JBPW =  32,JTAB =1000,JCTAB=120,JCTST=1800,JCTEXT=1200, &
     &          JWORK=80000,JKEY=46,JBYTE=80000)
!
!
      DIMENSION KBUFF(JBUFL)
!
      CHARACTER*256 CF,COUT,CARG(4)
!
      EXTERNAL GETARG
!
!     ------------------------------------------------------------------
!*          1. INITIALIZE CONSTANTS AND VARIABLES.
!              -----------------------------------
      IF (LHOOK) CALL DR_HOOK('BUFRCHECK',0,ZHOOK_HANDLE)
 100  CONTINUE
!
!     MISSING VALUE INDICATOR
!
      NBYTPW=JBPW/8
      RVIND=1.7E38
      NVIND=2147483647
      N=0
      CF=' '
!
!     INPUT FILE NAME
!
!     GET INPUT AND OUTPUT FILE NAME.
!
      NARG=IARGC()
!
      IF(NARG.NE.2) THEN
         PRINT*,'USAGE -- bufr_check -i infile '
         STOP
      END IF
!
      DO 101 J=1,NARG
      CALL GETARG(J,CARG(J))
 101  CONTINUE
!
      IF(CARG(1).NE.'-i'.AND.CARG(1).NE.'-I'.OR.                        &
     &   CARG(2).EQ.' ') THEN
         PRINT*,'USAGE -- bufr_check -i infile '
         GOTO 500
      END IF
!
      CF=CARG(2)
      II=INDEX(CF,' ')
!
!*          1.2 OPEN FILE CONTAINING BUFR DATA.
!               -------------------------------
 120  CONTINUE
!
      IRET=0
      CALL PBOPEN(IUNIT,CF(1:II),'R',IRET)
      IF(IRET.EQ.-1) STOP 'OPEN FAILED'
      IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
      IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
!
!
!     -----------------------------------------------------------------
!*          3.  READ BUFR MESSAGE.
!               ------------------
 300  CONTINUE
!
      IERR=0
      KBUFL=0
      IRET=0
!
      CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET)
      IF(IRET.EQ.-1) THEN
         PRINT*,'NUMBER OF BUFR MESSAGES PROCCESSED-',N
         STOP 'EOF'
      END IF
      IF(IRET.EQ.-2) STOP 'FILE HANDLING PROBLEM'
      IF(IRET.EQ.-3) STOP 'ARRAY TOO SMALL FOR PRODUCT'
!
      N=N+1
!
!     -----------------------------------------------------------------
!*          4. EXPAND BUFR MESSAGE.
!              --------------------
 400  CONTINUE
!
      CALL RECL(N,KBUFL,KBUFF,KLEN,IERR)
      GO TO 300
!
 500  CONTINUE
      IF (LHOOK) CALL DR_HOOK('BUFRCHECK',1,ZHOOK_HANDLE)
      ENDPROGRAM BUFRCHECK
!
!
      SUBROUTINE RECL(K,KBUFL,KBUFF,KLEN,KERR)
!
!**** *RECL*
!
!
!     PURPOSE.
!     --------
!          GET TOTAL BUFR MESSAGE LENGTH.
!
!**   INTERFACE.
!     ----------
!
!          *CALL* *RECL(KBUFL,KBUFF,KLEN,KERR)*
!
!        INPUT :
!               *KBUFL*   -  LENGTH OF BUFR MESSAGE (WORDS)
!               *KBUFF*   -  ARRAY CONTAINING BUFR MESSAGE
!        OUTPUT:
!               *KLEN*    -  TOTAL BUFR LENGTH
!               *KERR*    -  RETURNED ERROR CODE
!                            0 - OK.
!
!     METHOD.
!     --------
!
!          NONE.
!
!     EXTERNALS.
!     ----------
!
!          BUNPKS          - UNPACK BIT PATTERN IN REPEATED WAY
!          BUNPCK          - UNPACK BIT PATTERN
!
!     REFERENCE.
!     ----------
!
!          NONE.
!
!     AUTHOR.
!     -------
!
!          M. DRAGOSAVAC    *ECMWF*       15/09/91.
!
!
!     MODIFICATIONS.
!     --------------
!
!          NONE.
!
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!      IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)
      IMPLICIT NONE
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!
      INTEGER :: JSUP,JSEC0,JSEC1,JSEC2,JSEC3,JSEC4,JELEM,JSUBS,JBYTE
      INTEGER :: JCVAL,JBUFL,JBPW,JTAB,JCTAB,JCTST,JCTEXT,JWORK,JKEY
      INTEGER :: IB,IBPT,IBPW,IBUFL,IBUFR,IWPT,IDUMMY,IED,IFLAG
      INTEGER :: ILEN0,ILEN1,ILEN2,ILEN3,ILEN4,ILEN5
      INTEGER :: K,KBUFL,KBUFF,KLEN,KERR
      INTEGER :: NBPW,NWPT,NBPT,NWPTB,NBPTB,NMASK
      INTEGER :: NVIND,RVIND,NBENP,NLTVNP,NWWP,NXXP,NYYP,NZZP
      REAL(KIND=8) :: EPS
      PARAMETER(JSUP =   9,JSEC0=   3,JSEC1= 40,JSEC2= 64 ,JSEC3=    4, &
     &          JSEC4=   2,JELEM=20000,JSUBS=400,JCVAL=150 ,JBUFL= 8192,&
     &          JBPW =  32,JTAB =1000,JCTAB=120,JCTST=1800,JCTEXT= 200, &
     &          JWORK=80000,JKEY=46)
!
      COMMON /BCOMWORK/ NBPW,NWPT,NBPT,NWPTB,NBPTB,NMASK(JBPW)          &
     &,                 NVIND,RVIND,NBENP,NLTVNP,NWWP,NXXP,NYYP,NZZP,EPS
!
      DIMENSION KBUFF(*)
      DIMENSION IBUFR(4)
!
      CHARACTER*4 YBUFR
!
!     ------------------------------------------------------------------
!*          1.   EXPAND SECTION 0.
!                -----------------
      IF (LHOOK) CALL DR_HOOK('RECL',0,ZHOOK_HANDLE)
 100  CONTINUE
!
      KERR=0
      NBPW=JBPW
      IBPW=JBPW/8
      NWPT = 1
      NBPT = 0
      KLEN=0
      ILEN0=0
      ILEN1=0
      ILEN2=0
      ILEN3=0
      ILEN4=0
      ILEN5=0
!
!*          1.2  UNPACK FIRST FOUR OCTETS CONTAINING *BUFR*.
!                -------------------------------------------
!
      CALL BUNPKS(NBPW,KBUFF,IBUFR,NWPT,NBPT,8,0,4,KERR)
      IF(KERR.NE.0 .AND. LHOOK) CALL DR_HOOK('RECL',1,ZHOOK_HANDLE)
      IF(KERR.NE.0) RETURN
!
!*          1.3  CHECK IF FIRST FOUR OCTETS ARE 'BUFR'.
!                --------------------------------------
      YBUFR=CHAR(IBUFR(1))//CHAR(IBUFR(2))//                            &
     &      CHAR(IBUFR(3))//CHAR(IBUFR(4))
      IF(YBUFR.NE.'BUFR') THEN
         PRINT*,'FIRST FOUR CHARACTERS ARE NOT BUFR.'
         KERR=1
         IF (LHOOK) CALL DR_HOOK('RECL',1,ZHOOK_HANDLE)
         RETURN
      END IF
!
!*          1.4 UNPACK BUFR EDITION NUMBER (IT IS 8TH BYTE ).
!               ---------------------------------------------
!
      IWPT=56/NBPW+1
      IBPT=56-(IWPT-1)*NBPW
!
      CALL BUNPCK(NBPW,KBUFF,IED,IWPT,IBPT,8,KERR)
!
      IF(IED.GE.2) THEN
!
!*          1.5 UNPACK TOTAL LENGTH OF BUFR MESSAGE.
!               ------------------------------------
!
         CALL BUNPCK(NBPW,KBUFF,KLEN,NWPT,NBPT,24,KERR)
!
!
!*          2.9  CHECK IF LAST FOUR OCTETS ARE '7777'.
!                --------------------------------------
         NWPT = KLEN/IBPW
         NBPT = (KLEN-NWPT*IBPW)*8
         CALL BUNPKS(NBPW,KBUFF,IBUFR,NWPT,NBPT,8,0,4,KERR)
         YBUFR=CHAR(IBUFR(1))//CHAR(IBUFR(2))//                         &
     &         CHAR(IBUFR(3))//CHAR(IBUFR(4))
         IF(YBUFR(1:4).NE.'7777') THEN
            PRINT*,'WRONG BUFR MESSAGE---------------------------',K
            PRINT*,'7777 NOT AT WRITE PLACE.',YBUFR,' FOUND INSTEAD.'
            PRINT*,'TOTAL LENGTH UNPACKED  ',KLEN,' BYTES'
            IB=KBUFL
            PRINT*,'INPUT BUFR MESSAGE LENGTH ',IB,' BYTES'
            IF (LHOOK) CALL DR_HOOK('RECL',1,ZHOOK_HANDLE)
            RETURN
         END IF
         IF (LHOOK) CALL DR_HOOK('RECL',1,ZHOOK_HANDLE)
         RETURN
      END IF
!
!*          1.7 SET LENGTH OF SECTION 0.
!               ------------------------
!
      ILEN0= 4
!
!
!*          1.8 UNPACK LENGTH OF SECTION 1.
!               ----------------------------
!
      CALL BUNPCK(NBPW,KBUFF,ILEN1,NWPT,NBPT,24,KERR)
!
!*          1.9 SET THE POINTERS NWPTB AND NBPTB.
!               ---------------------------------
!               TO BEGINING OF THE NEXT SECTION.
!               --------------------------------
!
      CALL BUNEXS(ILEN1)
!
!
!*          2.0  UNPACK BUFR EDITION NUMBER/MASTER TABLE USED.
!                ---------------------------------------------
!
      CALL BUNPCK(NBPW,KBUFF,IDUMMY,NWPT,NBPT, 8,KERR)
!
!*          2.1  UNPACK ORIGINATING CENTRE.
!                --------------------------
      CALL BUNPCK(NBPW,KBUFF,IDUMMY,NWPT,NBPT,16,KERR)
!
!*          2.2  UNPACK UPDATE SEQUENCE NUMBER.
!                ------------------------------
!
      CALL BUNPCK(NBPW,KBUFF,IDUMMY,NWPT,NBPT, 8,KERR)
!
!*          2.3  UNPACK INTEGER VALUE OF THE OCTET CONTAINING
!                --------------------------------------------
!                 FLAG BITS(ZERO IF SECTION TWO IS NOT PRESENT).
!                 ----------------------------------------------
!
      CALL BUNPCK(NBPW,KBUFF,IFLAG,NWPT,NBPT, 8,KERR)
!
!*          2.4 SET THE POINTERS NWPT AND NBPT AT THE BEGINING OF SECTION.
!              -----------------------------------------------------------
!
      NWPT = NWPTB
      NBPT = NBPTB
!
      IF(IFLAG.NE.0) THEN
!
!*          2.5  UNPACK LENGTH OF SECTION 2.
!                ---------------------------
         CALL BUNPCK(NBPW,KBUFF,ILEN2,NWPT,NBPT,24,KERR)
!
         CALL BUNEXS(ILEN2)
!
      END IF
!
!
!*          2.6   UNPACK LENGTH OF SECTION 3.
!                 ---------------------------
!
      NWPT = NWPTB
      NBPT = NBPTB
      CALL BUNPCK(NBPW,KBUFF,ILEN3,NWPT,NBPT,24,KERR)
!
      CALL BUNEXS(ILEN3)
!
!
!*          2.7  UNPACK LENGTH OF SECTION 4.
!                ---------------------------
      NWPT = NWPTB
      NBPT = NBPTB
      CALL BUNPCK(NBPW,KBUFF,ILEN4,NWPT,NBPT,24,KERR)
!
      CALL BUNEXS(ILEN4)
!
!*          2.8  UNPACK LAST FOUR OCTETS CONTAINING '7777'.
!                ------------------------------------------
!
      NWPT = NWPTB
      NBPT = NBPTB
      CALL BUNPKS(NBPW,KBUFF,IBUFR,NWPT,NBPT,8,0,4,KERR)
!
!*          2.9  CHECK IF FIRST FOUR OCTETS ARE 'BUFR'.
!                --------------------------------------
      YBUFR=CHAR(IBUFR(1))//CHAR(IBUFR(2))//                            &
     &      CHAR(IBUFR(3))//CHAR(IBUFR(4))
      IF(YBUFR(1:4).NE.'7777') THEN
         PRINT*,'WRONG BUFR MESSAGE---------------------------',K
         PRINT*,' LENGTH OF SECTION 0',ILEN0
         PRINT*,' LENGTH OF SECTION 1',ILEN1
         PRINT*,' LENGTH OF SECTION 2',ILEN2
         PRINT*,' LENGTH OF SECTION 3',ILEN3
         PRINT*,' LENGTH OF SECTION 4',ILEN4
         PRINT*,' LENGTH OF SECTION 5',ILEN5
         IB=KBUFL
         PRINT*,' INPUT RECORD LENGTH',IB,' BYTES'
         IF (LHOOK) CALL DR_HOOK('RECL',1,ZHOOK_HANDLE)
         RETURN
      END IF
!
      ILEN5=4
      KLEN=ILEN0+ILEN1+ILEN2+ILEN3+ILEN4+ILEN5
!
      IBUFL=KBUFL
      IF(KLEN.GT.IBUFL) THEN
         PRINT*,'WRONG BUFR MESSAGE---------------------------',K
         PRINT*,' LENGTH OF SECTION 0',ILEN0
         PRINT*,' LENGTH OF SECTION 1',ILEN1
         PRINT*,' LENGTH OF SECTION 2',ILEN2
         PRINT*,' LENGTH OF SECTION 3',ILEN3
         PRINT*,' LENGTH OF SECTION 4',ILEN4
         PRINT*,' LENGTH OF SECTION 5',ILEN5
         IB=KBUFL
         PRINT*,' INPUT RECORD LENGTH',IB,' BYTES'
         PRINT*,' INPUT RECORD TOO SHORT.'
         IF (LHOOK) CALL DR_HOOK('RECL',1,ZHOOK_HANDLE)
         RETURN
      END IF
!
!         -----------------------------------------------------------------
!
      IF (LHOOK) CALL DR_HOOK('RECL',1,ZHOOK_HANDLE)
      RETURN
      ENDSUBROUTINE RECL
