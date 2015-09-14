SUBROUTINE GATHERSPA(YDGEOMETRY,PGSPA3,PGSPA2,PLSPA3,PLSPA2)

!**** *GATHERSPA*  - Gather partitioned spectral arrays to global form

!     Purpose.
!     --------
!           Gather global versions of SPA3, SPA2 on each PE

!**   Interface.
!     ----------
!        *CALL* *GATHERSPA(...)

!        Explicit arguments :
!        --------------------
!        PGSPA3(NFLEVG,NSPEC2G,*) : Global version of SPA3 (output)
!        PGSPA2(NSPEC2G,*)        : Global version of SPA2 (output)
!        PLSPA3(NFLEVG,NSPEC2,*)  : Local version of SPA3 (input)
!        PLSPA2(NSPEC2,*)         : Local version of SPA2 (input)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPL_SEND, MPL_RECV  -  communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Lars Isaksen *ECMWF*
!      Original  : 96-02-02

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher      17-Mar-2004 Wavelet Jb
!      O.Spaniel     22-02-2006 correction
!      M.Fisher      01-10-2008 non-buffered sends, and remove TOVS cv
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLAP   , ONLY : YRLAP
USE YOMMP0   , ONLY : NPROC, MYPROC, NPRCIDS
USE YOMTAG   , ONLY : MTAGCAIN
USE YOMLUN   , ONLY : NULERR
USE MPL_MODULE,ONLY : MPL_SEND, MPL_RECV, MPL_WAIT, JP_NON_BLOCKING_STANDARD
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)  :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(OUT) :: PGSPA3(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT) :: PGSPA2(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PLSPA3(:,:,:)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PLSPA2(:,:)

REAL(KIND=JPRB),ALLOCATABLE :: ZSPAS(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSPAR(:)

INTEGER(KIND=JPIM) :: ISPINDX(YDGEOMETRY%YRDIM%NSPEC2MX),ISENDREQ(NPROC)

INTEGER(KIND=JPIM) :: ILEN,IBUFLEN,I,IM,ISP,ITAG,IRECV,ILREC&
 & ,IRECVID,IRECVSETA,IRECVSETB,IRECVLEV,IRECVNUMP,ISPEC2RCV&
 & ,ILEV,ISPG,ISEND,IA,IB,JFIE,JMLOC,JIR,JLEV,JROC,JN,JMN,IS3D,IS2D

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "pe2set.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GATHERSPA',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, NSPEC2=>YDDIM%NSPEC2, NSPEC2MX=>YDDIM%NSPEC2MX, &
 & NUMP=>YDDIM%NUMP, &
 & NFLEVL=>YDDIMV%NFLEVL, NFLEVLMX=>YDDIMV%NFLEVLMX, &
 & MYMS=>YRLAP%MYMS, NASM0=>YRLAP%NASM0, NASM0G=>YRLAP%NASM0G, &
 & MYLEVS=>YDMP%MYLEVS, NALLMS=>YDMP%NALLMS, NPSP=>YDMP%NPSP, &
 & NPSURF=>YDMP%NPSURF, NPTRLL=>YDMP%NPTRLL, NPTRMS=>YDMP%NPTRMS, &
 & NUMLL=>YDMP%NUMLL, NUMPP=>YDMP%NUMPP)

IS3D=SIZE(PGSPA3,3)
IS2D=SIZE(PGSPA2,2)

ILEN=(NFLEVL*IS3D+IS2D*NPSP)*NSPEC2
IBUFLEN=(NFLEVLMX*IS3D+IS2D)*NSPEC2MX
ALLOCATE(ZSPAS(ILEN))
ALLOCATE(ZSPAR(IBUFLEN))

IF (SIZE(PLSPA3,3)/=IS3D .OR. (NPSP==1 .AND. SIZE(PLSPA2,2)/=IS2D)) THEN
  WRITE (NULERR,*) 'DIMENSIONS OF INPUT AND OUTPUT ARRAYS DO NOT MATCH:'
  WRITE (NULERR,*) 'SIZE(PGSPA3,3)=',IS3D,' SIZE(PLSPA3,3)=',SIZE(PLSPA3,3)
  WRITE (NULERR,*) 'SIZE(PGSPA2,2)=',IS2D,' SIZE(PLSPA2,2)=',SIZE(PLSPA2,2)
  CALL ABOR1 ('DIMENSIONS OF INPUT AND OUTPUT ARRAYS DO NOT MATCH')
ENDIF

!     1.    Store local SPA3 and SPA2 in a communication buffer
!           ---------------------------------------------------

I=0
DO JFIE=1,IS3D
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    DO JIR=0,1
      DO JN=IM,NSMAX
        ISP=NASM0(IM)+(JN-IM)*2+JIR
        DO JLEV=1,NFLEVL
          I=I+1
          ZSPAS(I)=PLSPA3(JLEV,ISP,JFIE)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
ENDDO

IF (NPSP == 1) THEN
  DO JFIE=1,IS2D
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      DO JIR=0,1
        DO JN=IM,NSMAX
          I=I+1
          ISP=NASM0(IM)+(JN-IM)*2+JIR
          ZSPAS(I)=PLSPA2(ISP,JFIE)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF (I /= ILEN) CALL ABOR1(' GATHERSPA : ERROR IN ILEN')
!     ------------------------------------------------------------------

!     2.    Send local spectral arrays to all PEs
!           --------------------------------------------------------
ITAG=MTAGCAIN
DO JROC=1,NPROC-1
  ISEND=MOD(MYPROC+JROC-1,NPROC)+1
  CALL MPL_SEND(ZSPAS(1:ILEN),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
   &KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JROC),&
   & CDSTRING='GATHERSPA:')  
ENDDO

!     2.1   Receive local arrays and store in global array

DO JROC=1,NPROC-1
  IRECV=MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  CALL MPL_RECV(ZSPAR(1:IBUFLEN),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
   & KOUNT=ILREC,KFROM=IRECVID,CDSTRING='GATHERSPA:')  

  CALL PE2SET(IRECVID,IA,IB,IRECVSETA,IRECVSETB)
  IRECVLEV=NUMLL(IRECVSETB)
  IRECVNUMP=NUMPP(IRECVSETA)

  ISPEC2RCV=0
  DO JMLOC=1,IRECVNUMP
    IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
    DO JIR=0,1
      DO JN=IM,NSMAX
        ISPEC2RCV=ISPEC2RCV+1
        ISPINDX(ISPEC2RCV)=NASM0G(IM)+(JN-IM)*2+JIR
      ENDDO
    ENDDO
  ENDDO
  IF (ILREC /= (IRECVLEV*IS3D+IS2D*NPSURF(IRECVSETB))*ISPEC2RCV) THEN
    WRITE(NULERR,*) ' Lengths: ',ILREC &
     & ,(IRECVLEV*IS3D+IS2D*NPSURF(IRECVSETB))*ISPEC2RCV, IRECV
    CALL ABOR1(' GATHERSPA : RECEIVED MESSAGE WRONG LENGTH')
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

ENDDO

!    2.2    Wait for all the message passing to complete
DO JROC=1,NPROC-1
  CALL MPL_WAIT(ZSPAS,KREQUEST=ISENDREQ(JROC),CDSTRING='GATHERSPA:: WAIT')
ENDDO

!     ------------------------------------------------------------------

!     3.    Store this PEs spectral arrays in global version
!           ------------------------------------------------

DO JFIE=1,IS3D
  DO JLEV=1,NFLEVL
    ILEV=MYLEVS(JLEV)
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      DO JIR=0,1
        DO JN=IM,NSMAX
          ISPG=NASM0G(IM)+(JN-IM)*2+JIR
          ISP =NASM0 (IM)+(JN-IM)*2+JIR
          PGSPA3(ILEV,ISPG,JFIE)=PLSPA3(JLEV,ISP,JFIE)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
ENDDO

IF (NPSP == 1) THEN
  DO JFIE=1,IS2D
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      DO JIR=0,1
        DO JN=IM,NSMAX
          ISPG=NASM0G(IM)+(JN-IM)*2+JIR
          ISP =NASM0 (IM)+(JN-IM)*2+JIR
          PGSPA2(ISPG,JFIE)=PLSPA2(ISP,JFIE)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF(ALLOCATED(ZSPAS))DEALLOCATE(ZSPAS)
IF(ALLOCATED(ZSPAR))DEALLOCATE(ZSPAR)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GATHERSPA',1,ZHOOK_HANDLE)
END SUBROUTINE GATHERSPA
