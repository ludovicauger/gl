SUBROUTINE UPDTIM1S(KSTEP,PTDT,PTSTEP)


USE YOMLUN1S , ONLY : NULOUT
USE YOMLOG1S , ONLY : CFFORC
USE YOMRIP   , ONLY : NSSSSS   ,NSTADD   ,NSTASS   ,RTIMST   , &
     &            RSTATI   ,RTIMTR   ,RHGMT    ,REQTIM   ,RSOVR    ,&
     &            RDEASO   ,RDECLI   ,RWSOVR   ,RIP0     ,RCODEC   ,&
     &            RSIDEC   ,RCOVSR   ,RSIVSR   ,RTDT
USE YOMCST   , ONLY : RPI      ,RDAY     ,REA      ,RI0, REPSM
USE YOERIP   , ONLY : RIP0M    ,RCODECM  ,RSIDECM  ,RCOVSRM  ,&
     &            RSIVSRM
USE YOMDYN1S , ONLY : NSTEP    ,TSTEP
USE YOMCC1S  , ONLY : VCALB ,VCLAIL   ,VCLAIH  

USE YOMGPD1S , ONLY : VFALBF   ,&
     &                VFALUVP,VFALUVD,VFALNIP,VFALNID , &
     &                VFLAIL,VFLAIH ,VFTVL,VFTVH

USE YOMDPHY  , ONLY : NPOI
USE YOEPHY, ONLY: LECTESSEL

#ifdef DOC

!**** *UPDTIM1S* - UPDATE TIME OF THE ONE COLUMN SURFACE MODEL 

!     Purpose.
!     --------
!     UPDATE TIME OF THE ONE COLUMN SURFACE MODEL 

!**   Interface.
!     ----------
!        *CALL* *UPDTIM1S(KSTEP,PTDT,PTSTEP)

!        Explicit arguments :
!        --------------------
!        KSTEP : TIME STEP INDEX
!        PTDT  : TIME STEP LEAPFROG
!        PTSTEP: TIME STEP

!        Implicit arguments :
!        --------------------
!        YOMRIP

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the 
!        one column surface model 

!     Author.
!     -------
!        Jean-Francois Mahfouf and Pedro Viterbo  *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-03-22

!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE
#include "fctast.h"
#include "fcttim.h"

!* Arguments
INTEGER(KIND=JPIM) :: KSTEP
REAL(KIND=JPRB) :: PTDT,PTSTEP

!* Local variables
INTEGER(KIND=JPIM) :: ITIME,IZT,IPR,NRADFR,ISTADD,ISTASS,IYMD,IHM,IDD,&
     &      IMM,IYYYY,IHH,ISS,IMT1,IMT2,IYT1,IYT2,JL
REAL(KIND=JPRB) :: ZTETA,ZSTATI,ZHGMT,ZDEASOM,ZDECLIM,ZEQTIMM,ZSOVRM,&
     &      ZWSOVRM,ZJUL,ZTIMTR,ZT1,ZT2,ZT,ZWEI1,ZWEI2
!          ,ZRVCOV(0:20) !original CTESSEL (0:7)

#include "surf_inq.h"
 

ITIME=NINT(PTSTEP)
IZT=NINT(PTSTEP*(REAL(KSTEP)+0.5))
!CBH      IZT=NINT(PTSTEP*(REAL(KSTEP)))
RSTATI=REAL(IZT)
NSTADD=IZT/NINT(RDAY)
NSTASS=MOD(IZT,NINT(RDAY))
RTIMTR=RTIMST+RSTATI
IPR=0
IF(IPR.EQ.1)THEN
  WRITE(UNIT=NULOUT,FMT='(1X,'' TIME OF THE MODEL '',E20.14,&
     & '' TIME SINCE START '',E20.14)') RTIMTR,RSTATI
ENDIF
RHGMT=REAL(MOD(NINT(RSTATI)+NSSSSS,NINT(RDAY)))

ZTETA=RTETA(RTIMTR)
RDEASO=RRS(ZTETA)
RDECLI=RDS(ZTETA)
REQTIM=RET(ZTETA)
RSOVR =REQTIM+RHGMT
RWSOVR=RSOVR*2.*RPI/RDAY
RIP0=RI0*REA*REA/(RDEASO*RDEASO)

RCODEC=COS(RDECLI)
RSIDEC=SIN(RDECLI)

RCOVSR=COS(RWSOVR)
RSIVSR=SIN(RWSOVR)

RTDT=PTDT


!          2.   PARAMETERS FOR ECMWF-STYLE INTERMITTENT RADIATION 
!               -------------------------------------------------

NRADFR=1
ITIME=NINT( TSTEP)
IZT=NINT( TSTEP*(REAL(KSTEP)+0.5))
!CBH      IZT=NINT( TSTEP*(REAL(KSTEP)))
ZSTATI=REAL(IZT)+0.5*NRADFR*ITIME
ISTADD=IZT/NINT(RDAY)
ISTASS=MOD(IZT,NINT(RDAY))
ZTIMTR=RTIMST+ZSTATI
ZHGMT=REAL(MOD(NINT(ZSTATI)+NSSSSS,NINT(RDAY)))

ZTETA=RTETA(ZTIMTR)
ZDEASOM=RRS(ZTETA)
ZDECLIM=RDS(ZTETA)
ZEQTIMM=RET(ZTETA)
ZSOVRM =ZEQTIMM+ZHGMT                                 
ZWSOVRM=ZSOVRM*2.*RPI/RDAY
RIP0M=RI0*REA*REA/(ZDEASOM*ZDEASOM)

RCODECM=COS(ZDECLIM)
RSIDECM=SIN(ZDECLIM)

RCOVSRM=COS(ZWSOVRM)
RSIVSRM=SIN(ZWSOVRM)


!          2.   MODIFY SEASONALLY VARYING FIELDS 
!               --------------------------------

call dattim(zjul,iymd,ihm)
if (nstep == 0 .OR. ihm == 0000) then
!  Update albedo at 00 GMT, or define it for the first time step
  idd=ndd(iymd)
  imm=nmm(iymd)
  iyyyy=nccaa(iymd)
  ihh=ihm/100
  iss=60*ihh+60*mod(ihm,100)
  if (idd >= 15) then
    imt1=imm
    imt2=1+mod(imm,12)
    iyt1=iyyyy
    if(imt2 == 1) then
    iyt2=iyt1+1
  else
    iyt2=iyt1
  endif
else
  imt1=1+mod(imm+10,12)
  imt2=imm
  if(imt1 == 12) then
    iyt1=iyyyy-1
  else
    iyt1=iyyyy
  endif
  iyt2=iyyyy
endif
zt1=RTIME(iyt1,imt1,15,0)
zt2=RTIME(iyt2,imt2,15,0)
zt=RTIME(iyyyy,imm,idd,iss)
zwei1=(zt2-zt)/(zt2-zt1)
zwei2=1.-zwei1

vfalbf(:)=zwei1*vcalb(:,imt1)+zwei2*vcalb(:,imt2)
VFALUVP(:)=zwei1*vcalb(:,imt1)+zwei2*vcalb(:,imt2)
VFALUVD(:)=zwei1*vcalb(:,imt1)+zwei2*vcalb(:,imt2)
VFALNIP(:)=zwei1*vcalb(:,imt1)+zwei2*vcalb(:,imt2)
VFALNID(:)=zwei1*vcalb(:,imt1)+zwei2*vcalb(:,imt2)
VFLAIL(:)=zwei1*VCLAIL(:,imt1)+zwei2*VCLAIL(:,imt2)
VFLAIH(:)=zwei1*VCLAIH(:,imt1)+zwei2*VCLAIH(:,imt2)

!IF (LECTESSEL) THEN
! update LAIL LAIH BCL BCH 
!  CALL SURF_INQ(PRVCOV=ZRVCOV)
!
!    ! crop biome cover is dependant on LAI (not used in this version, rcov is kept cte according to lookup table)
!  DO JL=1,NPOI 
!    IF (VFTVL(JL)>=6) THEN
!      VFBCL(JL)=1._JPRB-EXP(-0.6_JPRB*VFLAIL(JL))
!   ELSE
!      VFBCL(JL) =ZRVCOV(INT(VFTVL(JL)))
!   ENDIF 
!   !high vegetation
!   VFBCH(JL) = ZRVCOV(INT(VFTVH(JL)))
!  END DO
! ENDIF

endif

RETURN
END SUBROUTINE UPDTIM1S
