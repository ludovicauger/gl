      SUBROUTINE UPDTIM(KSTEP,PTDT,PTSTEP,LDCLUPD)


      USE YOMDIM   , ONLY : NSMAX
      USE YOMCT0   , ONLY : LTWOTL   ,LMESSP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS   ,NSTADD   ,NSTASS   ,
     &            RTIMST   ,RSTATI   ,RTIMTR   ,RHGMT    ,REQTIM   ,
     &            RSOVR    ,RDEASO   ,RDECLI   ,RWSOVR   ,RIP0     ,
     &            RCODEC   ,RSIDEC   ,RCOVSR   ,RSIVSR   ,RDTSA    ,
     &            RDTSA2   ,RDTS62   ,RDTS22   ,RTDT
      USE YOMCST   , ONLY : RPI      ,RDAY     ,REA      ,REPSM    ,
     &            RA       ,RI0      ,RV       ,RCPV     ,RETV     ,
     &            RCW      ,RCS      ,RLVTT    ,RLSTT    ,RTT      ,
     &            RALPW    ,RBETW    ,RGAMW    ,RALPS    ,RBETS    ,
     &            RGAMS    ,RALPD    ,RBETD    ,RGAMD
      USE YOMDPHY  , ONLY : NVSF     ,NVCLIP   ,NVCLIV   ,NVCLIA   ,
     &            NVCLIG   ,NVCLIU   ,NTSSG
      USE YOMPHY   , ONLY : LMPHYS   ,LOZONE   ,LRAYFM   ,LSOLV    ,
     &            LRAYFM15
      USE YOMMCC   , ONLY : LMCC01   ,LMCC03   ,LMCCEC
      USE YOMNMIA  , ONLY : LACUMTND
      USE YOMNUD   , ONLY : NFNUDG   ,LNUDG
      USE YOMSNU   , ONLY : XPNUDG
      USE YOMDYN   , ONLY : TSTEP
      USE YOEPHY   , ONLY : LEPHYS   ,LEO3CH
      USE YOERAD   , ONLY : NOZOCL   ,NRADFR   ,NRADNFR  ,NRADSFR  ,
     &            LERAD6H
      USE YOMRAD15 , ONLY :           NRADFR15 ,NRADNFR15,NRADSFR15,
     &            LERAD6H15
      USE YOERIP   , ONLY : RIP0M    ,RCODECM  ,RSIDECM  ,RCOVSRM  ,
     &            RSIVSRM
      USE YOMRIP15 , ONLY : RIP0M15  ,RCODECM15,RSIDECM15,RCOVSRM15,
     &            RSIVSRM15

#ifdef DOC

!**** *UPDTIM*  - UPDATE TIME OF THE MODEL

!     Purpose.
!     --------
!     UPDATE TIME OF THE MODEL

!**   Interface.
!     ----------
!        *CALL* *UPDTIM(KSTEP,PTDT,PTSTEP,LDCLUPD)

!        Explicit arguments :
!        --------------------
!        KSTEP   : TIME STEP INDEX
!        PTDT    : TIME STEP LEAPFROG
!        PTSTEP  : TIME STEP
!        LDCLUPD : .TRUE. IF CALLED DURING A MODEL RUN EITHER:
!                       1) DURING INITIALISATION OF TENDENCIES
!                    OR 2) AFTER NMI IS COMPLETED
!                    (ONLY RELEVANT FOR A CLIMATE FILE UPDATE)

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
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        modified by Michel Deque 91-02-28  Update of climatic fields
!        Modified DEC 1992 by K. YESSAD: changing RDTFLS2 into RTDT (=PTDT).
!        modified by Michel Deque 94-09-05  Update of climatic fields
!        Modified by Pedro Viterbo: Update of SST for ECMWF long runs
!        Modified J.-J. Morcrette: 95-06-29 2time-levels for radiation
!        Modified J.-J. Morcrette: 96-03-08 intermittent EC radiation
!        Modified by A. Untch: 96-04 Update of O3 chemistry (ECMWF style)
!        Modified M. Deque: 96-07-02 nudging fields (UPDNUD)
!        Modified M. Deque: 98-03-04 nudging fields (UPDNUDSM) and frozen FMR
!        Modified by Pedro Viterbo: 97-10 Add LDCLUPD, to help update of
!                                        SST for ECMWF long runs
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
#include "fctast.h"
#include "fcttim.h"
#include "fcttrm.h"

      ITIME=NINT(PTSTEP)
      IF (LTWOTL) THEN
        IZT=NINT(PTSTEP*(REAL(KSTEP)+0.5))
      ELSE
        IZT=ITIME*KSTEP
      ENDIF
      RSTATI=REAL(IZT)
      NSTADD=IZT/NINT(RDAY)
      NSTASS=MOD(IZT,NINT(RDAY))
      ISTASS=MOD(IZT+43200-NSSSSS,NINT(RDAY))
      RTIMTR=RTIMST+RSTATI
      IPR=0
      IF(IPR.EQ.1)THEN
        WRITE(UNIT=NULOUT,FMT='(1X,'' TIME OF THE MODEL '',E20.14,
     &   '' TIME SINCE START '',E20.14)') RTIMTR,RSTATI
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

      RDTSA=0.5*PTDT/RA
      RDTSA2=RDTSA**2
      RDTS62=RDTSA2/6.
      RDTS22=RDTSA2/2.

      RTDT=PTDT

      IF(LNUDG)THEN
!       CALCULATION OF THE TIME WEIGTHS FOR NUDGING
        IF(NFNUDG.NE.7)THEN
          WRITE(NULOUT,'('' ERROR NFNUDG != 7'')')
          CALL ABOR1('UPDTIM: ABOR1 CALLED')
        ENDIF
        DO JSTEP=1,NFNUDG
          XPNUDG(JSTEP)=0.
        ENDDO
        ISTP1=MOD(IZT+ITIME,NINT(RDAY))
        IF(ISTP1.EQ.0)THEN
! IN FACT ISTP1=0 CORRESPONDS TO THE LAST STEP OF THE DAY         
          IBASE=5
          ZDEL=1.
        ELSE
          IBASE=2+(4*ISTP1)/NINT(RDAY)
          ZDEL=REAL(ISTP1)*4./RDAY-REAL(IBASE-2)
        ENDIF
        XPNUDG(IBASE-1)=-0.5*ZDEL*(1.-ZDEL)**2      
        XPNUDG(IBASE)=1.-0.5*ZDEL**2*(5.-3.*ZDEL)      
        XPNUDG(IBASE+1)=1.-0.5*(1-ZDEL)**2*(2.+3.*ZDEL)     
        XPNUDG(IBASE+2)=-0.5*ZDEL**2*(1-ZDEL)      
      ENDIF


!          2.   PARAMETERS FOR ECMWF-STYLE INTERMITTENT RADIATION 
!               -------------------------------------------------


      IF (LEPHYS.OR.(LMPHYS.AND.LRAYFM)) THEN

        IF (NSMAX.GE.63 .AND. LERAD6H) THEN
          IF (KSTEP*TSTEP .LT. 6.*3600.) THEN
            NRADFR=NRADSFR
          ELSE
            NRADFR=NRADNFR
          ENDIF
        ENDIF

        ITIME=NINT( TSTEP)
        IF (LTWOTL) THEN
          IZT=NINT( TSTEP*(REAL(KSTEP)+0.5))
        ELSE
          IZT=ITIME*KSTEP
        ENDIF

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
        ZTHETOZ=RTETA(RTIMTR)
        ZANGOZC=REL(ZTHETOZ)-1.7535
        ZCOTHOZ=COS(ZANGOZC)
        ZSITHOZ=SIN(ZANGOZC)

        CALL SUECOZO (ZANGOZC)
! NEW O3 CLIMATOLOGY:
        IF (NOZOCL.EQ.1 .AND. .NOT. LRAYFM15) THEN
          IF(MOD(KSTEP,NRADFR).EQ.0) THEN
            IMINUT=NINT((ZSTATI + REAL(NSSSSS))/60.)
            CALL SUECOZC ( NINDAT, IMINUT )
          ENDIF
        ENDIF

      ELSE IF (LRAYFM15) THEN

        IOZOCL15=1
        IF (NSMAX.GE.63 .AND. LERAD6H15) THEN
          IF (KSTEP*TSTEP .LT. 6.*3600.) THEN
            NRADFR15=NRADSFR15
          ELSE
            NRADFR15=NRADNFR15
          ENDIF
        ENDIF

        ITIME=NINT( TSTEP)
        IF (LTWOTL) THEN
          IZT=NINT( TSTEP*(REAL(KSTEP)+0.5))
        ELSE
          IZT=ITIME*KSTEP
        ENDIF

        ZSTATI=REAL(IZT)+0.5*NRADFR15*ITIME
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
        RIP0M15=RI0*REA*REA/(ZDEASOM*ZDEASOM)

        RCODECM15=COS(ZDECLIM)
        RSIDECM15=SIN(ZDECLIM)

        RCOVSRM15=COS(ZWSOVRM)
        RSIVSRM15=SIN(ZWSOVRM)
        ZTHETOZ=RTETA(RTIMTR)
        ZANGOZC=REL(ZTHETOZ)-1.7535
        ZCOTHOZ=COS(ZANGOZC)
        ZSITHOZ=SIN(ZANGOZC)

        CALL SUECOZO (ZANGOZC)
! NEW O3 CLIMATOLOGY:
        IF (NOZOCL.EQ.1) THEN
          IF(MOD(KSTEP,NRADFR15).EQ.0) THEN
            IMINUT=NINT((ZSTATI + REAL(NSSSSS))/60.)
            CALL SUECOZC ( NINDAT, IMINUT )
          ENDIF
        ENDIF

      ENDIF


!          3.     PARAMETERS USED FOR CLIMATE-TYPE RUNS
!                 -------------------------------------


      IF(NSTASS.LT.ITIME)THEN

!        Updates climatology Meteo-France style

        IF(LMCC01)THEN
          IGP=NVSF+2*NVCLIP+NVCLIA+NVCLIG
          IF(LMCC03)THEN
!                coupled SST and Sea-Ice Mask and albedo
            IGP=IGP+3+NTSSG
          ELSE
!                clim SST1+SST2 (2 consecutive months)
            IGP=IGP+2
          ENDIF
          IF(LSOLV)THEN
!                dom.veget+min.sto.res+clay+sand+depth+LAI1+LAI2+(Z0 therm)
            IGP=IGP+NVCLIV
          ENDIF
          IF(LOZONE)THEN
!                7 basic fields
            IGP=MAX(IGP,14)
          ENDIF
          IF (LMESSP) THEN
            CALL UPDCLIDM(IGP)
          ELSE
            CALL UPDCLISM(IGP)
          ENDIF
        ENDIF
        IF(LNUDG)THEN
          IGP=NVCLIU/NFNUDG
          IF (LMESSP) THEN
            CALL UPDNUDDM(IGP)
          ELSE
            CALL UPDNUDSM(IGP)
          ENDIF
        ENDIF
      ENDIF
      IF(ISTASS.LT.ITIME)THEN

!        Updates climatology (SST) ECMWF style

!  ***   NB: THE CHECK ON LDCLUPD PRECLUDES THE CALL
!            DURING THE ITERATIONS OF NMI;
!            THE CHECK ON LACUMTND PRECLUDES THE CALL DURING THE
!            ACCUMULATION OF TENDENCIES OF NMI

        IF (LMCCEC.AND.LDCLUPD.AND..NOT.LACUMTND) THEN
          CALL UPDCLIE(PTSTEP)
        ENDIF

!        Updates ozone chemistry

        IF (LEO3CH.AND.KSTEP.GE.0) THEN
          CALL UPDO3CH
        ENDIF

      ENDIF

      RETURN
      END SUBROUTINE UPDTIM
