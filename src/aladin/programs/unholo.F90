PROGRAM UNHOLO

! Purpose :
! -------
!   *UNHOLO*  - program for compressing coupling files

! Interface :
! ---------
!        *MAIN PROGRAM* *UNHOLO*

! Externals :
! ---------
!
! Method :
! ------
! Deompression of coupling files by removing the central part of the fields.
! The file is decompressed by re-creating an artificial non-physical field
! in the center of the domain. If the file to be decompressed is not decompressed
! the program exit with a return value of 2.
!
! Reference :
! ---------
!
! Author :
! ------
!   15-01-2011 AUGER Ludovic

! Modifications :
! -------------
! A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                         and renamed namelists and functions
! P.Marguinaud 10-10-2013 Use LFICAS
!-----------------------------------------------------------------------------

USE YOMCST     , ONLY : RDAY     ,RPI      ,RA
USE TPM_DISTR, ONLY : D
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK  
USE YOMLUN   , ONLY :  NULOUT
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,NPRTRW  ,NPRINTLEV,LMPOFF, &
     & LOUTPUT
USE YOMDIM   , ONLY : NSMAX    ,NDGLG    ,NMSMAX   ,NDGUXG,NSEFRE,NSPECG,NSPEC2G
USE YOMGEM   , ONLY : NLOENG
USE YOMMP    , ONLY : N_REGIONS_NS ,N_REGIONS_EW  
USE YOMMP0   , ONLY : LSPLIT   ,NCOMBFLEN,LEQ_REGIONS, LSYNC_TRANS 
USE YOMTRANS , ONLY : NPROMATR ,NEPROMATR, RDISTR_E
USE YOEPHY   , ONLY : LERADI
USE YEMGEO   , ONLY : EXWN,EYWN 
USE YEMDYN   , ONLY : TCDIS
USE FOURIER_IN_MOD
USE TPM_TRANS, ONLY :NPROMA,NGPBLKS
USE YEMDIM , ONLY : NISNAX,NISMAX
USE YEMLAP   , ONLY : YRLEP  

!-----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), PARAMETER :: JPFILES=1      ! Number of FA files to read
INTEGER(KIND=JPIM), PARAMETER :: JPLENFNAME=14  ! Max.length of a FA filename
INTEGER(KIND=JPIM), PARAMETER :: JPLENFRAME=16  ! length of a FA file frame
INTEGER(KIND=JPIM), PARAMETER :: JPULOUT=6      ! Output logical unit number
INTEGER(KIND=JPIM), PARAMETER :: JPXGEO=18      ! FA software parameters
INTEGER(KIND=JPIM), PARAMETER :: JPXPAH=8       ! FA software parameters 
INTEGER(KIND=JPIM), PARAMETER :: JPLENDATE=11   ! FA software parameters

INTEGER(KIND=JPIM) :: ISHOUR
INTEGER(KIND=JPIM) :: J
INTEGER(KIND=JPIM) :: IREP,IMAX,IINF,IRDAY,IFANREP
INTEGER(KIND=JPIM) :: INLATI,INXLON,INIVER,ITRONC,ITYPTR
INTEGER(KIND=JPIM) :: IUL,IJ,IOF
INTEGER(KIND=JPIM) :: IDATEFILE(JPLENDATE,JPFILES)
INTEGER(KIND=JPIM) :: INLOPA(JPXPAH)
INTEGER(KIND=JPIM) :: IMAXLEV,IMAXTRUNC,IMAXGL,IMAXLON,IGPTOTG,ISPEC2G
INTEGER(KIND=JPIM) :: ISMAX,IMSMAX,IARTICLES,IART,JM,II,IPOS
INTEGER(KIND=JPIM), ALLOCATABLE :: IISMAX(:), IISNAX(:)
INTEGER(KIND=JPIM)               :: IDIM0GG(0:300)
INTEGER(KIND=8),ALLOCATABLE :: IVALCO(:)
INTEGER(KIND=JPIM)  ::  INBPDG, INBCSP, IDMOPL
INTEGER(KIND=JPIM)  ::  IITEST
INTEGER(KIND=JPIM)  ::  IBITCOMP
INTEGER(KIND=JPIM)  ::  INTROU, INARES, INAMAX
REAL(KIND=JPRB) :: ZREF,ZSCAL,ZEPS
REAL(KIND=JPRB) :: ZSINLA(JPXGEO)
REAL(KIND=JPRB) :: ZRD2DG,ZELX,ZELY,ZEDELX,ZEDELY

REAL(KIND=JPRB), ALLOCATABLE :: ZVALH(:),ZVBH(:),ZLOCPGP(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGP1(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPEC1(:),ZSPEC2(:),ZLOCSPEC(:,:)

CHARACTER(LEN=JPLENFRAME) :: CLFRAME
CHARACTER(LEN=JPLENFNAME) :: CLFNAME, CLF

CHARACTER(LEN=16),ALLOCATABLE :: CL_CNAME_ARTICLE(:)
CHARACTER(LEN=16) :: CLFIELD
LOGICAL :: LLMAP
REAL(KIND=JPRB), ALLOCATABLE :: ZGP_PACK(:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM),ALLOCATABLE :: IVSETSC2(:)
INTEGER(KIND=JPIM) :: ICPLSIZE,IPACK,IDLUX,IDGUX
INTEGER(KIND=JPIM) :: INGRIB,ISTRON,IPUILA,ILEVEL,ILNOMA,ILONGD,ILONGA,IPOSEX
CHARACTER(LEN=16)  :: CLNOMA
REAL(KIND=JPRB),ALLOCATABLE :: ZVALCO(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZREALG(:)
REAL(KIND=8) :: ZCHMID(4),Z1,Z2,Z3,Z4
REAL(KIND=4),ALLOCATABLE :: ZVALCO_COMPACT(:)
INTEGER(KIND=8),ALLOCATABLE :: IVALCO_COMPACT(:)
CHARACTER(len=32) :: clarg

!-----------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "suetrans.intfb.h"
!#include "espareord.intfb.h"
#include "fcttim.func.h"
#include "espareord.intfb.h"


#include "echien.h"
#include "einv_trans.h"
#include "edir_trans.h"

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('UNHOLO',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------------

!        0.  Defaults and namelist initialization
!            ------------------------------------

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
CALL GETARG(1,clarg)
IF (clarg /= '') THEN
READ(clarg,'(I4)') ICPLSIZE
ELSE
ICPLSIZE=20
ENDIF
CALL GETARG(2,clarg)
IF (clarg /= '') THEN
READ(clarg,'(I4)') IBITCOMP
ELSE
IBITCOMP=14
ENDIF

IUL=11
IOF=17
CLFRAME='FULLPOS'
CLFNAME='FA_FILENAME001'

ISHOUR=3600
ZSCAL=100.
ZEPS=1.E-6_JPRB

CALL FALIMU(IMAXLEV,IMAXTRUNC,IMAXGL,IMAXLON)

RPI=2.0_JPRB*ASIN(1.0_JPRB)
RA=6371229._JPRB
IRDAY=ISHOUR*24
RDAY=REAL(IRDAY) !needed for fcttim :-(


! reading namelist (file names and nsign to have adding or subtracting)

!-----------------------------------------------------------------------------

!*       1.  Opening the Arpege/Aladin files - various checks
!            ------------------------------------------------

CLFNAME='FILECMP' !Better change the namelist variable
INIVER=IMAXLEV
ALLOCATE(ZVALH(0:IMAXLEV),ZVBH(0:IMAXLEV))

!Open file
IMAX=1
CALL FAITOU(IREP,IUL,.TRUE.,CLFNAME,'OLD',.FALSE.,.FALSE.,0,IMAX,IMAX,CLFRAME)
IF (IREP/=0) THEN
   CLF=CLFNAME
   WRITE(JPULOUT,*) 'PROBLEM WITH OPENING ',CLF,' ERROR CODE:',IREP
   CALL ABOR1('UNHOLO : PROBLEM OPENING A FILE')
ENDIF

!Tagging output unit as a coupling file
CALL LFILEC (IREP,IUL,'CADRE-FRANKSCHMI',ZCHMID,4)
IF (ZCHMID(2)==-2.0_JPRB) THEN
CALL FAITOU(IREP,IOF,.TRUE.,'FILEOUT','NEW',.FALSE.,.FALSE.,0,IMAX,IMAX,CLFRAME)
CALL FADIES(IREP,IUL,IDATEFILE(1,1))
CALL FANDAR(IREP,IOF,IDATEFILE(1,1))

! Check framework
IINF=1
CALL ECHIEN(CLFRAME,ITYPTR,LLMAP,ITRONC,INLATI,INXLON,INLOPA,&
     & ZSINLA,INIVER,ZREF,ZVALH,ZVBH,IINF,ZEPS,JPULOUT)

DEALLOCATE(ZVALH,ZVBH)

!retrieve articles number

!set-up some spectral array variables used for initializing transform (suetrans)

ISMAX=ITRONC
IMSMAX=ITYPTR
ALLOCATE(IISMAX(0:ISMAX),IISNAX(0:IMSMAX))
CALL ELLIPS(ISMAX,IMSMAX,IISNAX,IISMAX)
ISPEC2G=0
DO J=0,IMSMAX
   ISPEC2G=ISPEC2G+4*(IISNAX(J)+1)
ENDDO

DEALLOCATE(IISMAX,IISNAX)

ALLOCATE(ZSPEC1(ISPEC2G),ZSPEC2(ISPEC2G))
ZSPEC1(:)=0._JPRB
ZSPEC2(:)=0._JPRB

IGPTOTG=INLATI*INXLON
ALLOCATE(ZGP1(IGPTOTG),ZGP_PACK(IGPTOTG))

DO J=1,IGPTOTG
  ZGP1(J)=0._JPRB
ENDDO

!Geometry initialization for suetrans use, 
!because a lots of geometry intialiazation
!are done outside suetrans

NPROC=1
NPRGPNS=1
NPRGPEW=1
NPRTRW=1
NPRINTLEV=0
LOUTPUT=.FALSE.
LMPOFF=.FALSE.
N_REGIONS_NS=1 
N_REGIONS_EW=1
NDGLG=INLATI
IDGUX=INLOPA(6)
IDLUX=INLOPA(4)
NSMAX=ITRONC
NMSMAX=ITYPTR
NDGUXG=INLOPA(6)
ALLOCATE(NLOENG(1:NDGLG))
NLOENG(:)=INXLON
LSPLIT=.FALSE.
NCOMBFLEN=1800000
LEQ_REGIONS=.FALSE.
LSYNC_TRANS=.FALSE.
NPROMATR=0
NEPROMATR=0 
RDISTR_E=0.
LERADI=.FALSE.
ZRD2DG=180.0_JPRB/3.141592653589
IF (ZSINLA(2) < 0.0_JPRB) THEN
   ZEDELX=MOD(ZSINLA(7)*ZRD2DG,360._JPRB)
   ZEDELY=MOD(ZSINLA(8)*ZRD2DG,360._JPRB)
ELSE
   ZEDELX=ZSINLA(7)
   ZEDELY=ZSINLA(8)
ENDIF
ZELX=REAL(INXLON,JPRB)*ZEDELX
ZELY=REAL(NDGLG,JPRB)*ZEDELY
EXWN=6.2831853071795862/ZELX
EYWN=6.2831853071795862/ZELY
TCDIS=0.

ALLOCATE(NISNAX(0:NMSMAX))
ALLOCATE(NISMAX(0:NSMAX))
CALL ELLIPS(NSMAX,NMSMAX,NISNAX,NISMAX)
ALLOCATE(YRLEP%NCPLM  (0:NMSMAX))
ALLOCATE(YRLEP%NCPL2M  (0:NMSMAX))
ALLOCATE(YRLEP%NCPL4M  (0:NMSMAX))
DO JM=0,NMSMAX
   YRLEP%NCPLM (JM) = 1*(NISNAX(JM)+1) 
   YRLEP%NCPL2M(JM) = 2*(NISNAX(JM)+1)
   YRLEP%NCPL4M(JM) = 4*(NISNAX(JM)+1)
ENDDO
NSEFRE=0
DO JM=0,NMSMAX
   NSEFRE=NSEFRE+4*(NISNAX(JM)+1)
ENDDO
NSPECG=NSEFRE/2
NSPEC2G=NSPECG*2
DO JM=0,NMSMAX
  IDIM0GG(JM)=IPOS
  IPOS=IPOS+YRLEP%NCPL4M(JM)
ENDDO

!suetrans initialization for transforms
CALL SUETRANS

!further initalization for transform, geometry linked, 

ALLOCATE(ZLOCSPEC(1,D%NGPTOT))
ALLOCATE(ZVALCO(IGPTOTG+2))
ALLOCATE(ZREALG(IGPTOTG+2))
NPROMA = D%NGPTOT
NGPBLKS = (D%NGPTOT-1)/NPROMA+1
ALLOCATE(ZLOCPGP(NPROMA,1,NGPBLKS))
ALLOCATE(IVSETSC2(1))
IVSETSC2=1
ZLOCPGP=0.
ZLOCSPEC=0.

ALLOCATE(ZVALCO_COMPACT(IGPTOTG)) 
ALLOCATE(IVALCO_COMPACT(IGPTOTG)) 

!coupling zone size

CALL FAVEUR ( IREP, IUL,  INGRIB, INBPDG, INBCSP, ISTRON, IPUILA, IDMOPL )
!CALL FAGIOT( 2,16,18,20,1,5)
!CALL FAGOTE(IREP,IOF,0,16,18,20,1,5)

CALL LFINAF (IREP, IUL, IARTICLES, INTROU, INARES, INAMAX)

!retrieve article names
ALLOCATE(CL_CNAME_ARTICLE(IARTICLES))

CALL LFIPOS (IREP, IUL)

DO IART = 1, IARTICLES
  CALL LFICAS (IREP, IUL, CL_CNAME_ARTICLE (IART), ILONGA, IPOSEX, .TRUE.)
ENDDO

!Loop over each article of file
DO IART=1,IARTICLES
   
   ZVALCO=0.
   CLFIELD=CL_CNAME_ARTICLE(IART)
   IF (CLFIELD(1:5)=='CADRE'.OR.(CLFIELD(1:7)=='FULLPOS').OR.(CLFIELD(1:16)=='DATE-DES-DONNEES')) CYCLE
   ILEVEL=1   
   ZGP1=0
   ZSPEC1=0   

   CALL LFINFO (IFANREP,11,CLFIELD,ILONGA,IPOSEX)
   IF (ALLOCATED(IVALCO)) DEALLOCATE(IVALCO)
   ALLOCATE(IVALCO(ILONGA))

   IF ((CLFIELD(1:16)=="SPECSURFGEOPOTEN").OR.(CLFIELD(1:16)=="SURFPRESSION")) THEN
      CALL FAGOTE(IREP,17,0 , 16,  18 , 20 , 1 , 5)
      CALL LFILEC (IREP,11,CLFIELD,IVALCO,ILONGA)

!you have to activate one of the following writing option :

!option 1
   CALL LFIECR (IREP,17,CLFIELD,IVALCO,ILONGA)

!option 2
!      CALL FANUMU (17,IRANG)
!      CALL FADECI (IREP,IRANG,CLFIELD,IVALCO,ILONGA,ZSPEC1,.TRUE.)
!      CALL FACOND(IREP,17,CLFIELD(1:1),ILEVEL,CLFIELD(5:),ZSPEC1,.TRUE.,CLNOMA, ILNOMA, ZVALCO,ILONGD)
!      CALL FAISAN(IREP,17,CLFIELD,ZVALCO,ILONGD)

   ELSE

      ! the problem is to know the size of LFILEC, rightly coded that data should be 
      ! an output of the reading routine, if not what is the point of giving a specific name
      ! and call a specific complicated routine ?

      IPACK=0
      DO IJ=1,NDGLG
         DO II=1,INXLON
            IF ((IJ<=ICPLSIZE).OR.(IJ>=IDGUX-ICPLSIZE).OR.(II<=ICPLSIZE).OR.&
                 &(II>=IDLUX-ICPLSIZE)) THEN
               IPACK=IPACK+1
            ENDIF
         ENDDO
      ENDDO
      !  ILONGA=INT((IPACK+1)/2)
      IF (ALLOCATED(IVALCO_COMPACT)) DEALLOCATE(IVALCO_COMPACT)
      ALLOCATE(IVALCO_COMPACT(IPACK))

      CALL LFILEC (IREP,11,CLFIELD,IVALCO_COMPACT(1:ILONGA),ILONGA)
      !CALL UNCOMPACT(ZGP_PACK(1:IPACK),IPACK,6,15,IVALCO_COMPACT(1:IPACK)) 
      CALL UNCOMPACT(ZGP_PACK(1:IPACK),IPACK,8,IBITCOMP,IVALCO_COMPACT(1:IPACK))    
      IITEST=0
      IF (CLFIELD(1:15)=='PROFTEMPERATURE') THEN
!        DO IJ=1,NDGLG
!           DO II=1,INXLON
!IITEST=IITEST+1
!           ENDDO
!        ENDDO
!
      ENDIF
      ZLOCPGP=0.0
      IPACK=0

      DO IJ=1,NDGLG
         DO II=1,INXLON
            IF ((IJ<=ICPLSIZE).OR.(IJ>=IDGUX-ICPLSIZE).OR.(II<=ICPLSIZE).OR.&
                 &(II>=IDLUX-ICPLSIZE)) THEN
               IPACK=IPACK+1
               ZLOCPGP((IJ-1)*INXLON+II,1,1)=ZGP_PACK(IPACK)
            ENDIF
         ENDDO
      ENDDO

       !Before going to spectral space, you need to interpolate fields outside the coupling zone to
      !prevent gibbs effects
      DO IJ=1,NDGLG
         DO II=1,INXLON
            IF ((IJ>ICPLSIZE).AND.(IJ<IDGUX-ICPLSIZE).AND.&
                 &(II>ICPLSIZE).AND.(II<IDLUX-ICPLSIZE)) THEN
               Z1=1.0/(IJ-ICPLSIZE+0.0000000000001)
               Z2=1.0/(IDGUX-ICPLSIZE-IJ+0.0000000000001)
               Z3=1.0/(II-ICPLSIZE+0.0000000000001)
               Z4=1.0/(IDLUX-ICPLSIZE-II+0.0000000000001)
               ZLOCPGP((IJ-1)*INXLON+II,1,1)=(Z1*ZLOCPGP((ICPLSIZE-1)*INXLON+II,1,1)&
                    &+Z2*ZLOCPGP((IDGUX-ICPLSIZE-1)*INXLON+II,1,1)&
                    &+Z3*ZLOCPGP((IJ-1)*INXLON+ICPLSIZE,1,1)&
                    &+Z4*ZLOCPGP((IJ-1)*INXLON+IDLUX-ICPLSIZE,1,1))&
                    &/(Z1+Z2+Z3+Z4)
            ENDIF
            !                     ELSEIF (IJ>IDGUX) THEN
            !               ZLOCPGP((IJ-1)*INXLON+II,1,1)=(1./(NDGLG-IDGUX))*((NDGLG-IJ)*&
            !&ZLOCPGP((IDGUX-1)*INXLON+II,1,1)+(IJ-IDGUX)*ZLOCPGP(II,1,1))
            !            ELSEIF (II>IDLUX) THEN
            !                ZLOCPGP((IJ-1)*INXLON+II,1,1)=(1./(INXLON-IDLUX))*((INXLON-II)*&
            !&ZLOCPGP((IJ-1)*INXLON+IDLUX,1,1)+(II-IDLUX)*ZLOCPGP((IJ-1)*INXLON+1,1,1))
            !             ENDIF
            !!that case is not satisfactory
            !             IF((IJ>IDGUX).AND.(II>IDLUX)) THEN
            !                 ZLOCPGP((IJ-1)*INXLON+II,1,1)=(1./(INXLON-IDLUX))*((INXLON-II)*&
            !&ZLOCPGP((IDGUX-1)*INXLON+IDLUX,1,1)+(II-IDLUX)*ZLOCPGP(1,1,1))
            !              ENDIF
         ENDDO
      ENDDO

      ! if the reading hapenned well
      IF (IFANREP==0) THEN

         ! we want to write thoses fields into spectral space
         IF ((((CLFIELD(1:1)=='S').AND.(ICHAR(CLFIELD(2:2))>=48).AND.(ICHAR(CLFIELD(2:2))<=57))).OR.&
              &(CLFIELD(1:12)=='SURFPRESSION').OR.(CLFIELD(1:4)=='SPEC')) THEN 
            !spectral case, we need to transform the field into grid-point space 

            CALL EDIR_TRANS(PSPSC2=ZLOCSPEC,PGP2=ZLOCPGP,KPROMA=NPROMA,KVSETSC2=IVSETSC2)

            ZSPEC2=0.
            ZSPEC1=0.
            ZSPEC2(1:ISPEC2G)=ZLOCSPEC(1,1:ISPEC2G)
            CALL  ESPAREORD(1,ZSPEC1,ZSPEC2,.FALSE.)

            IF (CLFIELD(1:16)=="SPECSURFGEOPOTEN") THEN
               CALL FAGOTE(IREP,17,0 , 16,  18 , 20 , 1 , 5)
            ELSE
               CALL FAGOTE(IREP,17,2 , 16 , 18 , 20,1,5)
            ENDIF
            CALL FACOND(IREP,17,CLFIELD(1:1),ILEVEL,CLFIELD(5:),ZSPEC1,.TRUE.,CLNOMA, ILNOMA, ZVALCO,ILONGD)
            CALL FAISAN(IREP,17,CLFIELD,ZVALCO,ILONGD) 
         ELSE
            !case the field is not spectral
            CALL FAGOTE(IREP,17,2,16,18,10,1,5)
            !CALL FAGOTE(IREP,17,0,16,16,25,1,5)
            CALL FACOND(IREP,17,CLFIELD(1:1),ILEVEL,CLFIELD(5:),ZLOCPGP,.FALSE.,CLNOMA, ILNOMA, ZVALCO,ILONGD)
            CALL FAISAN(IREP,17,CLFIELD,ZVALCO,ILONGD) 
            !IF (CLFIELD(1:8)=='SURFTEMP') THEN
            !CALL FACILE(IREP,17,CLFIELD(1:4),1,CLFIELD(5:),ZREALG,.FALSE.)
            !ENDIF 

         ENDIF
      ENDIF
   ENDIF
ENDDO
CALL FAIRME(IREP,17,'KEEP')
ELSE

WRITE(NULOUT,*) 'Not a compressed file, nothing to be done' 
STOP 2 

ENDIF
CALL FAIRME(IREP,11,'KEEP')

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('UNHOLO',1,ZHOOK_HANDLE)
END PROGRAM UNHOLO
