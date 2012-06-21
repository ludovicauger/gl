      SUBROUTINE SUOPH


      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NFLEVG   ,NSMAX    ,
     &            NS3D     ,NS2D     ,NTCMAX   ,NFGPUA
      USE YOMCT0   , ONLY : CNMEXP   ,CFCLASS  ,CTYPE    ,NCONF    ,
     &            NSTOP    ,LFDBOP   ,LARPEGEF ,LMESSP   ,LRETC    ,
     &            LWRTC
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCST   , ONLY : RDAY
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMOP    , ONLY : CFNSH    ,CFNTLSH  ,CFNGG    ,CFNISH   ,
     &            CFNIGG   ,CFNPL    ,CNMCA    ,CFNRF    ,CFNAN    ,
     &            CFNGR    ,CFNIN    ,CFNFUN   ,CFNSNC   ,CFNIT0   ,
     &            CFNPT0   ,CFNHWF   ,CFNOPA   ,CFNDEP   ,CFNGSH   ,
     &            CFNGGG   ,CFNDDH   ,CFPATH   ,CFNBS    ,CFNBGV   ,
     &            CFNCGL   ,CFNFGI   ,CFNANI   ,CFNFGIG  ,CFNANIG  ,
     &            CFNSKFY  ,CFNSKFZ  ,CFNTC    ,CTCCA    ,LINC     ,
     &            NFDBREF  ,NLPATH   ,MAXFIELD ,CFANS
      USE YOMGEM   , ONLY : NLOENG   ,NMENTC   ,NMENG    ,VALH     ,
     &            VBH      ,NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMLEG   , ONLY : RMU
      USE YOMLUN   , ONLY : NULNAM   ,NULERR
      USE YOMGRB   , ONLY : NTOTENS
      USE YOMDYN   , ONLY : TSTEP
      USE YOMDPHY  , ONLY : NGP
      USE YOMCFU   , ONLY : NFDCFU
      USE YOMXFU   , ONLY : NFDXFU
      USE YOMFPC   , ONLY : NFP3DF   ,NFP2DF  ,NFPPHY   ,NFPCFU   ,
     &            NFPXFU
      USE YOMFPG   , ONLY : NFPLEV

#ifdef DOC

!**** *SUOPH* - Routine to prepare input/output handling

!     Purpose.   To set uo common block YOMOP which contains file-
!     --------   handling parameters.

!**   Interface.
!     ----------
!        *CALL* *SUOPH*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments : COMMONS YOMOP and YOMOPC
!        --------------------

!     Method.
!     -------

!     Externals :   FAGIOT, SUFRAME
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-03-01
!        F.Rabier and J.N Thepaut : 91-01-15
!        Y.Bouteloup : 92-04-15 Poles in standard frame except
!          for NCONF equal 951 and 952 (CPREP2 and CPREP3)
!        R. El Khatib : 92-06-12 History Witness File
!        R. El Khatib : 92-09-16 parameterization of trajectory file
!                       name in output
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        D. Giard     : 93-08-24 File for bias : filtered guess - guess
!        Modified by M.Hanmrud    : 93-07-05 Use of ARPEGE file optional
!        Modified by R. EL Khatib : 94-04-29 Subroutine SUFRAME
!        Modified by M.Hamrud     : 94-09-19 New FDB software
!        Modified by M.Fisher     : 95-02-08 added CFNBGV and CFNCGL
!        Modified by J.N Thepaut  : 96-02-14 added CFNFGI and CFNANI
!        E. Andersson : 96-04-25 added CFNFGIG and CFNANIG
!        Modified by M. Janiskova : 96-11-13 added CFNTC for transmission
!                                            coef. for simpl.rad.scheme
!        Modified by M.Fisher     : 97-01-28 added CFNSKFY and CFNSKFZ
!        R. El Khatib : 98-01-30  : "exact" majoration for MAXFIELD
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of LLPOLE, LLPOLE1 and these variables in CALL SUFRAME.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
#include "namoph.h"

      CHARACTER CLDATE*8,CLTIME*2,CLFDB*3
      INTEGER ILMO(12)

#include "fcttim.h"

!     ------------------------------------------------------------------

!*       1.    SET FILE NAME FORMATS
!              ---------------------

      IF(LARPEGEF) THEN
        IF (.NOT.LMESSP) THEN
          MAXFIELD=1
        ELSE
          MAXFIELD=MAX(NS3D+NFGPUA,NFP3DF)*MAX(NFLEVG,NFPLEV)
     &            +MAX(NS2D,NFP2DF)  +MAX(NGP,NFPPHY)
     &            +MAX(NFDCFU,NFPCFU)+MAX(NFDXFU,NFPXFU)
          CALL SUARPIO(1)
        ENDIF
      ENDIF

!*       1.1  WORK FILES AND DIAGNOSTIC OUTPUT
      NLPATH=INDEX(CFPATH,' ')-1
      CFNSH  =CFPATH(1:NLPATH)//CNMEXP(1:4)//'0000'//'   '
      CFNTLSH='ICMTL'//CNMEXP(1:4)//'0000'//'   '
      CFNGG  ='ICMGG'//CNMEXP(1:4)//'0000'//'   '
      CFNRF  ='ICMRF'//CNMEXP(1:4)//'0000'//'   '
      CFNFUN ='ICMCF'//CNMEXP(1:4)//'0000'//'   '
      CFNSNC ='ICMSC'//CNMEXP(1:4)//'0000'//'   '
      CFNIT0 ='ICMD0'//CNMEXP(1:4)//'0000'//'   '
      CFNPT0 ='ICMS0'//CNMEXP(1:4)//'0000'//'   '
      CFNOPA ='ECMWF'//CNMEXP(1:4)//'0000'//'   '

!*       1.2  DIAGNOSTIC OUTPUT FILE NAMES
!*            PX: PRESSURE LEVEL, CONTROL VARIABLE
!*            MX: MODEL LEVEL, CONTROL VARIABLE
!*            MG: MODEL LEVEL, GRADIENT
!*            MD: MODEL LEVEL, DEPARTURES (for 151)
!*            MB: MODEL LEVEL, RANDOM BACKGROUND VECTOR
!*            ME: MODEL LEVEL, (SCALED) EIGENVECTOR OF THE HESSIAN
      CFNPL ='PX'//CNMEXP(1:4)//'000'//'+'//'0000'
      CFNAN ='MX'//CNMEXP(1:4)//'000'//'+'//'0000'
      CFNGR ='MG'//CNMEXP(1:4)//'000'//'+'//'0000'
      CFNIN ='MI'//CNMEXP(1:4)//'000'//'+'//'0000'
      CFNDEP='MD'//CNMEXP(1:4)//'000'//'+'//'0000'
      CFNBGV='MB'//CNMEXP(1:4)//'000'
      CFNCGL='ME'//CNMEXP(1:4)//'000'
      CFNSKFY='MY'//CNMEXP(1:4)//'000'
      CFNSKFZ='MZ'//CNMEXP(1:4)//'000'

!*       1.3 TRANSMISSION COEFFICIENTS FILE NAME
!*
      CFNTC='ICMRC'//CNMEXP(1:4)//'0000'//'   '

!     ------------------------------------------------------------------

!*       2.    PREPARE INITIAL DATA UNITS.
!              ----------------------------
      CFNISH='ICMSH'//CNMEXP(1:4)//'INIT'//'   '
      CFNIGG='ICMGG'//CNMEXP(1:4)//'INIT'//'   '
      CFNGSH='ICMSH'//CNMEXP(1:4)//'IMIN'//'   '
      CFNGGG='ICMGG'//CNMEXP(1:4)//'IMIN'//'   '
      CFNDDH='DHFTT'//CNMEXP(1:4)//'IMIN'//'   '
      CFNBS ='ICMSH'//CNMEXP(1:4)//'BIAS'//'   '
      CFANS ='ICMSH'//CNMEXP(1:4)//'SURF'//'   '

      CFNFGI ='ICMSH'//CNMEXP(1:4)//'FGIN'//'   '
      CFNANI ='ICMSH'//CNMEXP(1:4)//'ANIN'//'   '
      CFNFGIG='ICMGG'//CNMEXP(1:4)//'FGIN'//'   '
      CFNANIG='ICMGG'//CNMEXP(1:4)//'ANIN'//'   '

!     ------------------------------------------------------------------

!*       3.    INITIALISE STANDARD FRAME OF *FA*
!              ---------------------------------
      IF(LARPEGEF) THEN
!*       3.1  MODIFICATION OF IMPLICITS OPTIONS
        IF (NSMAX.LE.11) THEN
          INGRIB=2
          INBPDG=24
          INBCSP=24
          ISTRON=NSMAX-1
          IPUILA=0
          IDMOPL=10
          CALL FAGIOT(INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
        ENDIF

!*       3.2  DEFINE STANDARD FRAME

        CNMCA = 'CADRE.STANDARD  '
        LLGARD = .TRUE.
        CALL SUFRAME(CNMCA,RMUCEN,RLOCEN,RSTRET,NSTTYP,NSMAX,
     &   NDGLG,NDLON,NLOENG(1),NMENG(1),RMU(1),LLGARD,NFLEVG,
     &   VP00,VALH,VBH)

        IF (LWRTC.OR.LRETC) THEN

          IF (NTCMAX.LE.11) THEN
            IINGRIB=2
            IINBPDG=24
            IINBCSP=24
            IISTRON=NTCMAX-1
            IIPUILA=0
            IIDMOPL=10
            CALL FAGIOT(IINGRIB,IINBPDG,IINBCSP,IISTRON,IIPUILA,
     &       IIDMOPL)
          ENDIF

          CTCCA = 'CADRE.RADCOEF  '
          CALL SUFRAME(CTCCA,RMUCEN,RLOCEN,RSTRET,NSTTYP,
     &     NTCMAX,NDGLG,NDLON,NLOENG(1),NMENTC(1),RMU(1),
     &     LLGARD,NFLEVG,VP00,VALH,VBH)

        ENDIF

      ENDIF


!     ------------------------------------------------------------------

!*       4.    INITIALISE INCREMENTAL SWITCH AND WITNESS FILE NAME
!              ---------------------------------------------------

!        4.1 Set implicit default values

      LINC=.FALSE.
      CFNHWF='hiwif'

!        4.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
      ENDIF

      CALL POSNAM(NULNAM,'NAMOPH')
      READ(NULNAM,NAMOPH)

! -------------------------------------------------------------------

!*       5.    PREPARE FOR USE OF FIELDS DATA BASE.
!              ------------------------------------

      IF(LFDBOP) THEN

!*       5.1   SET UP FDB
        IF (IABS(NCONF)/100.EQ.8) THEN
          ISECRUN = NSTOP * TSTEP
          ISSSSS  = ISECRUN+NSSSSS
          IDAYINC = ISSSSS/86400
          IDD     = NDD(NINDAT)
          IMM     = NMM(NINDAT)
          IYYYY   = NCCAA(NINDAT)
          CALL UPDCAL(IDD,IMM,IYYYY,IDAYINC,ID1,IM1,IYYYY1,ILMO,-1)
          IINDAT  = ID1+100*IM1+10000*IYYYY1
          ISSSSS  = MOD(ISSSSS,86400)
        ELSE
          IINDAT  = NINDAT
          ISSSSS  = NSSSSS
        ENDIF

        ISTAT = IINITFDB()
        IF(NTOTENS.EQ.0) THEN
          CLFDB='fdb'
        ELSE
          CLFDB='eps'
        ENDIF
        ISTAT = IOPENFDB(CLFDB,NFDBREF,'w')

        IF(ISTAT.NE.0) THEN
          WRITE(NULERR,'(A,I4)') 'ERROR OPENING FDB,ISTAT = ',ISTAT
          CALL ABOR1('SUOPH-ERROR OPENING FDB')
        ENDIF

        WRITE(CLDATE,'(I8.8)') IINDAT 
        WRITE(CLTIME,'(I2.2)') NCTH(ISSSSS)
        ISTAT = ISETVALFDB(NFDBREF,'class',  CFCLASS(1:2))   
        ISTAT = ISETVALFDB(NFDBREF,'stream', 'oper')   
        ISTAT = ISETVALFDB(NFDBREF,'domain', 'g')   
        ISTAT = ISETVALFDB(NFDBREF,'expver', CNMEXP(1:4))   
        ISTAT = ISETVALFDB(NFDBREF,'date',   CLDATE)
        ISTAT = ISETVALFDB(NFDBREF,'time',   CLTIME)
        ISTAT = ISETVALFDB(NFDBREF,'type',   CTYPE(1:2))   

      ENDIF

! -------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUOPH
