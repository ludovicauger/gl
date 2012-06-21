SUBROUTINE EGATHERSPA(PGSPA3,PGSPA2,PGSPA1,PGTOVSCV,PLSPA3,PLSPA2,PLSPUB,PLSPVB,PTOVSCVX)

!**** *EGATHERSPA*  - Gather partitioned spectral arrays to global form

!     Purpose.
!     --------
!           Gather global versions of SPA3, SPA2, SPA1 and TOVSCVX arrays
!           on each PE

!**   Interface.
!     ----------
!        *CALL* *EGATHERSPA(PGSPA3,PGSPA2,PGSPA1,PGTOVSCV)

!        Explicit arguments :
!        --------------------
!        PGSPA3(NFLEVG,NSPEC2G,*)    : Global version of SPA3 (output)
!        PGSPA2(NSPEC2G,*)           : Global version of SPA2 (output)
!        PGSPA1(NFLEVG,2)            : Global version of SPA1 (output)
!        PGTOVSCV(NOBTOVG,NVVATOVV)  : Global version of TOVSCVX (output)
!        PLSPA3(NFLEVG,NSPEC2,*)     : Local version of SPA3 (optional)
!                                      (If not specified, then SPA3 from YOMSP is used)
!        PLSPA2(NSPEC2,*)            : Local version of SPA2 (optional)
!                                      (If not specified, then SPA2 from YOMSP is used)
!        PLSPUB(NFLEVG)              : Local version of SPUB (optional)
!                                      (If not specified, then SPUB from YOMSP is used)
!        PLSPVB(NFLEVG)              : Local version of SPVB (optional)
!                                      (If not specified, then SPVB from YOMSP is used)
!        PTOVSCVX(NVATOVLEN,NVATOVV) : Local version of TOVSCVX (optional)
!                                      (If not specified, then TOVSCVX from YOMTVRAD is used)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation
!     For Aladin, firstly, we treat the horizontal spectral fields (spa3,spa2)
!     in a similar way to Arpege. Secondly, we send the mean wind components
!     stored on the m=0 owning processor to all the other procs.

!     Externals.
!     ----------
!        MPL_SEND, MPL_RECV  -  communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Claude Fischer *Meteo-France*

!     Modifications.
!     --------------
!        Original  : 96-02-02 : by Lars Isaksen (gatherspa)
!     Erik Andersson 98-07-06 : TOVS control variable
!     Claude Fischer 99-04-26 : duplicate egatherspa for Aladin
!     Claude Fischer 01-03-16 : new mpl message passing
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     M. Janousek    05-05-24 : adding optional local input fields
!                               following the GATHERSPA changes
!                    NOTICE: since EGATHERSPA is currently called from nowhere
!                            it could not be actually tested
!     O.Spaniel      22-02-2006 : formal phasing CY31 
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVLMX ,&
 & NSPEC2   ,NSPEC2MX ,NUMP  
USE YOMDIMO  , ONLY : NOBNTV
USE YOMCT0   , ONLY : NPROC    ,NPRTRW
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPUB     ,SPVB
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPL4M   ,NESM0    ,NESM0G
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NUMPP    ,&
 & NPTRMS   ,NALLMS   ,NUMLL    ,NPTRLL   ,MYLEVS   ,&
 & NPSURF   ,NPSP     ,NPROCM   ,MYSETW  
USE YOMTAG   , ONLY : MTAGCAIN
USE YOMTVRAD , ONLY : TOVSCVX  ,NVATOVOFF,NVATOVLEN,NVATOVLENP
USE YOMCVA   , ONLY : NVATOVV
USE YOMVAR   , ONLY : LTOVSCV  ,LTSCV
USE YOMLUN   , ONLY : NULERR
USE MPL_MODULE,ONLY : MPL_SEND, MPL_RECV
USE YOMTS    , ONLY :TSCVX

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGSPA3(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGSPA2(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGSPA1(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGTOVSCV(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL, TARGET :: PLSPA3(:,:,:)
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL, TARGET :: PLSPA2(:,:)
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL, TARGET :: PLSPUB(:)
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL, TARGET :: PLSPVB(:)
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL, TARGET :: PTOVSCVX(:,:)

REAL(KIND=JPRB),ALLOCATABLE :: ZSPAS(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSPAR(:)
REAL(KIND=JPRB), POINTER    :: ZSPA3(:,:,:), ZSPA2(:,:) &
                            &, ZSPUB(:), ZSPVB(:), ZTOVSCVX(:,:)
REAL(KIND=JPRB) :: ZSPUVB(2*NFLEVL)
INTEGER(KIND=JPIM) :: ISPINDX(NSPEC2MX)
INTEGER(KIND=JPIM) :: ILEN,IBUFLEN,I,IM,ISP,ITAG,IRECV,ILREC &
 & ,IRECVID,IRECVSETA,IRECVSETB,IRECVLEV,IRECVNUMP,ISPEC2RCV &
 & ,ILEV,ISPG,ISEND,IA,IB &
 & ,JFIE,JMLOC,JLEV,J,JROC,JN,JMN &
 & ,IPROCM0,JPPR,IS2D,IS3D  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "pe2set.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EGATHERSPA',0,ZHOOK_HANDLE)

IS3D=SIZE(PGSPA3,3)
IS2D=SIZE(PGSPA2,2)

ILEN=(NFLEVL*IS3D+IS2D*NPSP)*NSPEC2
IBUFLEN=(NFLEVLMX*IS3D+IS2D)*NSPEC2MX
IF(LTOVSCV) THEN
  ILEN=ILEN+SIZE(TOVSCVX)
  IBUFLEN=IBUFLEN+NVATOVV*MAXVAL(NVATOVLENP)
ENDIF
ALLOCATE(ZSPAS(ILEN))
ALLOCATE(ZSPAR(IBUFLEN))

IF (PRESENT(PLSPA3)) THEN
  ZSPA3 => PLSPA3
ELSE
  ZSPA3 => SPA3
ENDIF

IF (PRESENT(PLSPA2)) THEN
  ZSPA2 => PLSPA2
ELSE
  ZSPA2 => SPA2
ENDIF

IF (PRESENT(PLSPUB)) THEN
  ZSPUB => PLSPUB
ELSE
  ZSPUB => SPUB
ENDIF

IF (PRESENT(PLSPVB)) THEN
  ZSPVB => PLSPVB
ELSE
  ZSPVB => SPVB
ENDIF

IF (PRESENT(PTOVSCVX)) THEN
  ZTOVSCVX => PTOVSCVX
ELSE
  ZTOVSCVX => TOVSCVX
ENDIF

IF (SIZE(ZSPA3,3)/=IS3D .OR. SIZE(ZSPA2,2)/=IS2D) THEN
  WRITE (NULERR,*) 'DIMENSIONS OF INPUT AND OUTPUT ARRAYS DO NOT MATCH:'
  WRITE (NULERR,*) 'SIZE(PGSPA3,3)=',IS3D,' SIZE(ZSPA3,3)=',SIZE(ZSPA3,3)
  WRITE (NULERR,*) 'SIZE(PGSPA2,2)=',IS2D,' SIZE(ZSPA2,2)=',SIZE(ZSPA2,2)
  CALL ABOR1 ('DIMENSIONS OF INPUT AND OUTPUT ARRAYS DO NOT MATCH')
ENDIF


!     1.    Store local SPA3 and SPA2 in a communication buffer
!           ---------------------------------------------------

I=0
DO JFIE=1,IS3D
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    DO JN=0,NCPL4M(IM)-1
      ISP=NESM0(IM)+JN
      DO JLEV=1,NFLEVL
        I=I+1
        ZSPAS(I)=ZSPA3(JLEV,ISP,JFIE)
      ENDDO
    ENDDO
  ENDDO
ENDDO

IF (NPSP == 1) THEN
  DO JFIE=1,IS2D
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      DO JN=0,NCPL4M(IM)-1
        I=I+1
        ISP=NESM0(IM)+JN
        ZSPAS(I)=ZSPA2(ISP,JFIE)
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF(LTOVSCV) THEN
  DO JFIE=1,NVATOVV
    DO J=1,NVATOVLEN
      I=I+1
      ZSPAS(I)=ZTOVSCVX(J,JFIE)
    ENDDO
  ENDDO
ENDIF

IF(LTSCV) THEN
   DO J=1,NOBNTV
     I=I+1
     ZSPAS(I)=TSCVX(J)
   ENDDO
ENDIF

IF (I /= ILEN) CALL ABOR1(' EGATHERSPA : ERROR IN ILEN')
!     ------------------------------------------------------------------

!     2.    Send local spectral arrays to all PEs
!           --------------------------------------------------------
ITAG=MTAGCAIN
DO JROC=1,NPROC-1

  ISEND=MOD(MYPROC+JROC-1,NPROC)+1
  CALL MPL_SEND(ZSPAS(1:ILEN),KDEST=NPRCIDS(ISEND),KTAG=ITAG,&
   & CDSTRING='EGATHERSPA:')  

  IRECV=MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  CALL MPL_RECV(ZSPAR(1:IBUFLEN),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG,&
   & KOUNT=ILREC,KFROM=IRECVID,CDSTRING='EGATHERSPA:')  

  CALL PE2SET(IRECVID,IA,IB,IRECVSETA,IRECVSETB)
  IRECVLEV=NUMLL(IRECVSETB)
  IRECVNUMP=NUMPP(IRECVSETA)

  ISPEC2RCV=0
  DO JMLOC=1,IRECVNUMP
    IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
    DO JN=0,NCPL4M(IM)-1
      ISPEC2RCV=ISPEC2RCV+1
      ISPINDX(ISPEC2RCV)=NESM0G(IM)+JN
    ENDDO
  ENDDO
  IF (ILREC /= (IRECVLEV*IS3D+IS2D*NPSURF(IRECVSETB))*ISPEC2RCV &
     & +NVATOVLENP(IRECV)*NVATOVV) THEN  
    WRITE(NULERR,*) ' Lengths: ',ILREC &
     & ,(IRECVLEV*IS3D+IS2D*NPSURF(IRECVSETB))*ISPEC2RCV &
     & ,NVATOVLENP(IRECV)*NVATOVV,IRECV  
    CALL ABOR1(' EGATHERSPA : RECEIVED MESSAGE WRONG LENGTH')
  ENDIF

  I=0
  DO JFIE=1,IS3D
    DO JMN=1,ISPEC2RCV
      DO JLEV=1,IRECVLEV
        ILEV=NPTRLL(IRECVSETB)-1+JLEV
        I=I+1
        PGSPA3(ILEV,ISPINDX(JMN),JFIE)=ZSPAR(I)
      ENDDO
    ENDDO
  ENDDO
  IF (NPSURF(IRECVSETB) == 1) THEN
    DO JFIE=1,IS2D
      DO JMN=1,ISPEC2RCV
        I=I+1
        PGSPA2(ISPINDX(JMN),JFIE)=ZSPAR(I)
      ENDDO
    ENDDO
  ENDIF

  IF(LTOVSCV) THEN
    DO JFIE=1,NVATOVV
      DO J=1,NVATOVLENP(IRECV)
        I=I+1
        PGTOVSCV(J+NVATOVOFF(IRECV),JFIE)=ZSPAR(I)
      ENDDO
    ENDDO
  ENDIF

ENDDO
!     ------------------------------------------------------------------

!     3.    Store this PEs spectral arrays in global version
!           ------------------------------------------------

DO JFIE=1,IS3D
  DO JLEV=1,NFLEVL
    ILEV=MYLEVS(JLEV)
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      DO JN=0,NCPL4M(IM)-1
        ISPG=NESM0G(IM)+JN
        ISP =NESM0 (IM)+JN
        PGSPA3(ILEV,ISPG,JFIE)=ZSPA3(JLEV,ISP,JFIE)
      ENDDO
    ENDDO
  ENDDO
ENDDO

IF (NPSP == 1) THEN
  DO JFIE=1,IS2D
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      DO JN=0,NCPL4M(IM)-1
        ISPG=NESM0G(IM)+JN
        ISP =NESM0 (IM)+JN
        PGSPA2(ISPG,JFIE)=ZSPA2(ISP,JFIE)
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF(LTOVSCV) THEN
  DO JFIE=1,NVATOVV
    DO J=1,NVATOVLEN
      PGTOVSCV(J+NVATOVOFF(MYPROC),JFIE)=ZTOVSCVX(J,JFIE)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!     4.    Send and/or store the mean wind components
!           ------------------------------------------

IPROCM0=NPROCM(0)
IF (MYPROC == IPROCM0) THEN
  DO JLEV=1,NFLEVL
    ZSPUVB(JLEV)=ZSPUB(JLEV)
    ZSPUVB(JLEV+NFLEVL)=ZSPVB(JLEV)
  ENDDO
  ILEN=2*NFLEVL
  DO JPPR=1,NPRTRW
    ITAG=MTAGCAIN+1000*IPROCM0+10000*JPPR
    IF (JPPR /= MYSETW) THEN
      CALL MPL_SEND(ZSPUVB(1:ILEN),KDEST=NPRCIDS(JPPR),KTAG=ITAG,&
       & CDSTRING='EGATHERSPA:')  
    ENDIF
  ENDDO
  DO JLEV=1,NFLEVL
    PGSPA1(JLEV,1)=ZSPUB(JLEV)
    PGSPA1(JLEV,2)=ZSPVB(JLEV)
  ENDDO
ELSE
  IRECV=IPROCM0
  IBUFLEN=2*NFLEVL
  ITAG=MTAGCAIN+1000*IPROCM0+10000*MYPROC
  CALL MPL_RECV(ZSPUVB(1:IBUFLEN),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG,&
   & KOUNT=ILREC,KFROM=IRECVID,CDSTRING='EGATHERSPA:')  

  DO JLEV=1,NFLEVL
    PGSPA1(JLEV,1)=ZSPUVB(JLEV)
    PGSPA1(JLEV,2)=ZSPUVB(JLEV+NFLEVL)
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('EGATHERSPA',1,ZHOOK_HANDLE)
END SUBROUTINE EGATHERSPA
