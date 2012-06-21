SUBROUTINE EGATHERSPA(PGSPA3,PGSPA2,PGSPA1,PGTOVSCV)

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
!        PGSPA3(NFLEVG,NSPEC2G,NS3D) : Global version of SPA3 (output)
!        PGSPA2(NSPEC2G,NS2D)        : Global version of SPA2 (output)
!        PGSPA1(NFLEVG,2)            : Global version of SPA1 (output)
!        PGTOVSCV(NOBTOVG,NVVATOVV)  : Global version of TOVSCVX (output)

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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVLMX ,NFLEVG   ,&
 & NSPEC2G  ,NSPEC2   ,NSPEC2MX ,NS3D     ,NS2D     ,NUMP  
USE YOMDIMO  , ONLY : NOBTOVG  ,NOBTOV   ,NOBTOVBP ,NOBTOVMX  ,&
 & NOBNTV
USE YOMCT0   , ONLY : NPROC    ,NPRTRW
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPUB     ,SPVB
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPL4M   ,NESM0    ,NESM0G
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NUMPP    ,&
 & NPTRMS   ,NALLMS   ,NUMLL    ,NPTRLL   ,MYLEVS   ,&
 & NPSURF   ,NPSP     ,NPROCM   ,MYSETW  
USE YOMTAG   , ONLY : MTAGCAIN
USE YOMTVRAD , ONLY : TOVSCVX  ,NVATOVOFF
USE YOMCVA   , ONLY : NVATOVV
USE YOMVAR   , ONLY : LTOVSCV  ,LTSCV
USE YOMLUN   , ONLY : NULERR
USE MPL_MODULE
USE YOMTS    , ONLY :TSCVX


IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGSPA3(NFLEVG,NSPEC2G,NS3D) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGSPA2(NSPEC2G,NS2D) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGSPA1(NFLEVG,2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGTOVSCV(NOBTOVG,NVATOVV) 
REAL(KIND=JPRB) :: ZSPAS((NFLEVL*NS3D+NS2D*NPSP)*NSPEC2+NVATOVV*NOBTOV)
REAL(KIND=JPRB) :: ZSPAR((NFLEVLMX*NS3D+NS2D)*NSPEC2MX+NVATOVV*NOBTOVMX)
REAL(KIND=JPRB) :: ZSPUVB(2*NFLEVL)
INTEGER(KIND=JPIM) :: ISPINDX(NSPEC2MX)
INTEGER(KIND=JPIM) :: ILEN,IBUFLEN,I,IM,ISP,ITAG,IRECV,ILREC &
 & ,IRECVID,IRECVSETA,IRECVSETB,IRECVLEV,IRECVNUMP,ISPEC2RCV &
 & ,ILEV,ISPG,ISEND,IA,IB &
 & ,JFIE,JMLOC,JLEV,J,JROC,JN,JMN &
 & ,IPROCM0,JPPR  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "pe2set.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EGATHERSPA',0,ZHOOK_HANDLE)
ILEN=SIZE(ZSPAS)
IBUFLEN=SIZE(ZSPAR)

!     1.    Store local SPA3 and SPA2 in a communication buffer
!           ---------------------------------------------------

I=0
DO JFIE=1,NS3D
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    DO JN=0,NCPL4M(IM)-1
      ISP=NESM0(IM)+JN
      DO JLEV=1,NFLEVL
        I=I+1
        ZSPAS(I)=SPA3(JLEV,ISP,JFIE)
      ENDDO
    ENDDO
  ENDDO
ENDDO

IF (NPSP == 1) THEN
  DO JFIE=1,NS2D
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      DO JN=0,NCPL4M(IM)-1
        I=I+1
        ISP=NESM0(IM)+JN
        ZSPAS(I)=SPA2(ISP,JFIE)
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF(LTOVSCV) THEN
  DO JFIE=1,NVATOVV
    DO J=1,NOBTOV
      I=I+1
      ZSPAS(I)=TOVSCVX(J,JFIE)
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
  IF (ILREC /= (IRECVLEV*NS3D+NS2D*NPSURF(IRECVSETB))*ISPEC2RCV &
     & +NOBTOVBP(IRECV)*NVATOVV) THEN  
    WRITE(NULERR,*) ' Lengths: ',ILREC &
     & ,(IRECVLEV*NS3D+NS2D*NPSURF(IRECVSETB))*ISPEC2RCV &
     & ,NOBTOVBP(IRECV)*NVATOVV,IRECV  
    CALL ABOR1(' EGATHERSPA : RECEIVED MESSAGE WRONG LENGTH')
  ENDIF

  I=0
  DO JFIE=1,NS3D
    DO JMN=1,ISPEC2RCV
      DO JLEV=1,IRECVLEV
        ILEV=NPTRLL(IRECVSETB)-1+JLEV
        I=I+1
        PGSPA3(ILEV,ISPINDX(JMN),JFIE)=ZSPAR(I)
      ENDDO
    ENDDO
  ENDDO
  IF (NPSURF(IRECVSETB) == 1) THEN
    DO JFIE=1,NS2D
      DO JMN=1,ISPEC2RCV
        I=I+1
        PGSPA2(ISPINDX(JMN),JFIE)=ZSPAR(I)
      ENDDO
    ENDDO
  ENDIF

  IF(LTOVSCV) THEN
    DO JFIE=1,NVATOVV
      DO J=1,NOBTOVBP(IRECV)
        I=I+1
        PGTOVSCV(J+NVATOVOFF(IRECV),JFIE)=ZSPAR(I)
      ENDDO
    ENDDO
  ENDIF

ENDDO
!     ------------------------------------------------------------------

!     3.    Store this PEs spectral arrays in global version
!           ------------------------------------------------

DO JFIE=1,NS3D
  DO JLEV=1,NFLEVL
    ILEV=MYLEVS(JLEV)
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      DO JN=0,NCPL4M(IM)-1
        ISPG=NESM0G(IM)+JN
        ISP =NESM0 (IM)+JN
        PGSPA3(ILEV,ISPG,JFIE)=SPA3(JLEV,ISP,JFIE)
      ENDDO
    ENDDO
  ENDDO
ENDDO

IF (NPSP == 1) THEN
  DO JFIE=1,NS2D
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      DO JN=0,NCPL4M(IM)-1
        ISPG=NESM0G(IM)+JN
        ISP =NESM0 (IM)+JN
        PGSPA2(ISPG,JFIE)=SPA2(ISP,JFIE)
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF(LTOVSCV) THEN
  DO JFIE=1,NVATOVV
    DO J=1,NOBTOV
      PGTOVSCV(J+NVATOVOFF(MYPROC),JFIE)=TOVSCVX(J,JFIE)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!     4.    Send and/or store the mean wind components
!           ------------------------------------------

IPROCM0=NPROCM(0)
IF (MYPROC == IPROCM0) THEN
  DO JLEV=1,NFLEVL
    ZSPUVB(JLEV)=SPUB(JLEV)
    ZSPUVB(JLEV+NFLEVL)=SPVB(JLEV)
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
    PGSPA1(JLEV,1)=SPUB(JLEV)
    PGSPA1(JLEV,2)=SPVB(JLEV)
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
