      SUBROUTINE UPDNUDDM(KGP)

!**** *UPDNUDDM*

!     PURPOSE.
!     --------

!     Updates the reference fields for nudging - distributed version

!**   INTERFACE.
!     ----------

!     CALL UPDNUDDM(KGP)
!              KGP = number of grid-point fields for nudging 


!     METHOD.
!     -------

!     Reads the analyses for 7 6h-ranges and fills the spectral and gridpoint
!      arrays

!     EXTERNALS.
!     ----------

!     UPDCAL
!     CHIEN
!     FAITOU
!     FADIES
!     FACILE
!     FAIRME
!     SC2RDG
!     SC2WRG
!     SPREORD

!     AUTHORS.
!     --------

!         M. DEQUE  JUL 96 .

!     MODIFICATIONS.
!     --------------
!     L.Isaksen  96-12-12 : Distributed memory version of spectral fields
!     M.Deque    98-03-04 : No more test on the hour of the ARPEGE files 


      USE YOMDIM   , ONLY : NDGL     ,NDGSUR   ,NDGSA    ,NDGSAG   ,
     &            NDGEN    ,NDLON    ,NDLSM    ,NFLEV    ,NFLEVL   ,
     &            NFPASS   ,NPROMA   ,NSMAX    ,NSEFRE   ,NSPEC2G  ,
     &            NSPEC2
      USE YOMLUN   , ONLY : NULOUT   ,NULCL1
      USE YOMCST   , ONLY : RDAY
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMLEG   , ONLY : RMU
      USE YOMLAP   , ONLY : NVALUE   ,NVAINDX  ,RLAPDI
      USE YOMDPHY  , ONLY : NGP
      USE YOMCT0   , ONLY : NQUAD    ,LIOGPP   
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS   ,NSTADD
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMNUD   , ONLY : NFNUDG   ,LNUDDI   ,LNUDLP   ,LNUDRM   ,
     &            LNUDSD   ,LNUDSH   ,LNUDSM   ,LNUDST   ,LNUDSV   ,
     &            LNUDTE   ,LNUDVO
      USE YOMSNU   , ONLY : TNUDTE   ,TNUDSH   ,TNUDDI   ,TNUDVO   ,
     &            TNUDSV   ,TNUDLP
      USE YOMMP    , ONLY : MYLEVS
      USE PTRGPD   , ONLY : MVUST    ,MVUSM    ,MVURM    ,MVUSD

      IMPLICIT LOGICAL(L)

      REAL ZREAL(NDLON*(NDGL+2))
      REAL ZFIELD(0:NDLSM,KGP,NDGSA:NDGEN)
      REAL ZSP1(NSEFRE),ZSP2(NSPEC2G)
      REAL ZSPECG(NSPEC2G)
      REAL ZGP (NPROMA,NGP)
      INTEGER ILMOIS(12),IDATEF(11)
      CHARACTER CLNOMC*16, CLNOMF*14, CLSTTO*7, CLSTTF*6
      CHARACTER CLNOMS*16
#include "fcttim.h"

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

      CALL ABOR1('UPDNUDDM: NOT YET FULLY DISTRIBUTED ')

!*
!     1. SETTING CONSTANT VALUES.
!     ---------------------------


!*    1.1 Arpege files
      LLNOMM=.TRUE.
      CLSTTO='OLD'
      CLSTTF='KEEP'
      LLERFA=.TRUE.
      LLIMST=.FALSE.
      INIMES=1
      INBARP=14
      CLNOMC='Cadre.Ana'
      INIVAU=0
      LLFICP=.FALSE.
      IF(NFNUDG.NE.7)THEN
        WRITE(NULOUT,'('' ERROR NFNUDG != 7'')')
        CALL ABOR1('UPDNUDDM: ABOR1 CALLED')
      ENDIF

!*    1.2 Calendar

      IJ0=NDD(NINDAT)
      IM0=NMM(NINDAT)
      IA0=NCCAA(NINDAT)
      IJOUR=1
      IMOIS=1
      IAN  =1
      CALL UPDCAL(IJ0,IM0,IA0,NSTADD,IJOUR,IMOIS,IAN,ILMOIS,NULOUT)
!      6 hours backwards
      IHOUR=(NSSSSS*24)/NINT(RDAY)-6
      IDAY=IJOUR
      IMONTH=IMOIS
      IYEAR=IAN
      IF(IHOUR.LT.0) THEN
        IHOUR=IHOUR+24
        IINC=-1
        CALL UPDCAL(IDAY,IMONTH,IYEAR,IINC,IJOUR,IMOIS,IAN
     &   ,ILMOIS,NULOUT)
        IDAY=IJOUR
        IMONTH=IMOIS
        IYEAR=IAN
      ENDIF   

!*
!     2. READING 6-HOURLY VALUES.
!     ---------------------------


!*    2.1 Beginning of the loop on the 7 steps


      DO JSTEP=1,NFNUDG
        WRITE(NULOUT,'('' NUDGING FIELDS: STEP'',I2)')JSTEP
        IIYEAR=MOD(IYEAR,100)
        WRITE(UNIT=CLNOMF,FMT='(''RX'',I2.2,I2.2,I2.2,I2.2)')
     &   IIYEAR,IMONTH,IDAY,IHOUR
        CALL FAITOU (IREP,NULCL1,LLNOMM,CLNOMF,CLSTTO,LLERFA,LLIMST,
     &   INIMES,INBARP,INBARI,CLNOMC)
        ZEPS=1.E-10
        IINF=0
        CALL CHIEN  (CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET
     &   ,NSMAX,NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV
     &   ,VP00,VALH,VBH,NQUAD,IINF,NDGSA,NDGEN
     &   ,ZEPS,LLFICP,NULOUT)
        CALL FADIES(IREP,NULCL1,IDATEF)
        IF(  (IDATEF(1).NE.IYEAR).OR.(IDATEF(2).NE.IMONTH)
     &   .OR.(IDATEF(3).NE.IDAY)
     &   )THEN
          WRITE(NULOUT,'('' ERROR IDATEF: '',11I5/'' DATE: '',4I5)')
     &     IDATEF,IYEAR,IMONTH,IDAY,IHOUR
          CALL ABOR1('UPDNUDDM: ABOR1 CALLED')
        ENDIF
      IF(IDATEF(4).NE.IHOUR) THEN
          WRITE(NULOUT,'('' WARNING IDATEF: '',11I5/'' DATE: '',4I5)')
     &     IDATEF,IYEAR,IMONTH,IDAY,IHOUR
      ENDIF
!      Increment of the date in the analyses
        IHOUR=IHOUR+6
        IF(IHOUR.GE.24) THEN
          IHOUR=IHOUR-24
          IINC=1
          CALL UPDCAL(IDAY,IMONTH,IYEAR,IINC,IJOUR,IMOIS,IAN
     &     ,ILMOIS,NULOUT)
          IDAY=IJOUR
          IMONTH=IMOIS
          IYEAR=IAN
        ENDIF   

!*    2.2 IO Scheme

        IF(LIOGPP) THEN
          IMAXRECS=NDGEN-NDGSA+1
          IREADS=0
          CALL MIOBUFR(NIOGPP,NIOBFGP,ZDUM
     &     ,ZDUM,NBLIOGP)
          CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
        ENDIF


!*    2.3 Indices for horizontal loops

        LLPOLE=.FALSE.
        IF (LLFICP) THEN
          IF (LLPOLE) THEN
            IDEB2=0
            IFIN=NDGL+1
          ELSE
            IDEB2=1
            IFIN=NDGL
          ENDIF
        ELSE
          IDEB2=1
          IFIN=NDGL
        ENDIF
        IF (LLFICP.AND..NOT.LLPOLE ) THEN
          IINDEX=NLOEN(1)
        ELSE
          IINDEX=0
        ENDIF
        IFIELD=0

!*    2.4 Reading VCLIU


        IF(LNUDST)THEN
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,NULCL1,'SURF',1,
     &     'TEMPERATURE ',ZREAL,.FALSE.)
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,''SURFTEMPERATURE READ FROM ARPEGE FILE'',
     &     '' FIELD:'',I3)') IFIELD
        ENDIF
        IF(LNUDSM)THEN
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,NULCL1,'SURF',1,
     &     'RESERV.EAU  ',ZREAL,.FALSE.)
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,''SURFRESERV.EAU READ FROM ARPEGE FILE'',
     &     '' FIELD:'',I3)') IFIELD
        ENDIF
        IF(LNUDRM)THEN
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,NULCL1,'PROF',1,
     &     'RESERV.EAU ',ZREAL,.FALSE.)
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,''PROFRESERV.EAU READ FROM ARPEGE FILE'',
     &     '' FIELD:'',I3)') IFIELD
        ENDIF
        IF(LNUDSD)THEN
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,NULCL1,'SURF',1,
     &     'RESERV.NEIGE',ZREAL,.FALSE.)
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,''SURFRESERV.NEIGE READ FROM ARPEGE FILE'',
     &     '' FIELD:'',I3)') IFIELD
        ENDIF
!*    2.5 Field extension

!     Eulerian case when LLPOLE=LRPOLE.AND.NDGSA.LT.0
!     average of "1" in "0"  and  average of "NDGL" in "NDGL+1"
        DO JF=1,IFIELD
          DO JGL=IDEB2,IFIN
            ZFIELD(0,JF,JGL)=ZFIELD(NLOEN(JGL),JF,JGL)
            ZFIELD(NLOEN(JGL)+1,JF,JGL)=ZFIELD(1,JF,JGL)
            ZFIELD(NLOEN(JGL)+2,JF,JGL)=ZFIELD(2,JF,JGL)
          ENDDO
        ENDDO
        IF(IDEB2.EQ.1.AND.LLPOLE) THEN
          DO JF=1,IFIELD
            ZNP=0.0
            ZSP=0.0
            DO JLON=1,NLOEN(1)
              ZNP=ZNP+ZFIELD(JLON,JF,1)/NLOEN(1)
              ZSP=ZSP+ZFIELD(JLON,JF,NDGL)/NLOEN(1)
            ENDDO
            DO JLON=0,NLOEN(1)+2
              ZFIELD(JLON,JF,0)=ZNP
              ZFIELD(JLON,JF,NDGL+1)=ZSP
            ENDDO
          ENDDO
        ENDIF
!     Additional case for Semi-Lagrangian when NDGSUR=2 (more if LCUD)
!     (See RMU array in  suleg.F  and   RATATH array in sugem1b.F)
!     If  LRPOLE : "0"  average  of "1"  ; "NDGL+1" average  of "NDGL"
!     If  LRPOLE : "-1" symetric of "1"  ; "NDGL+2" symetric of "NDGL"
!     If  .NOT.  : "0"  symetric of "1"  ; "NDGL+1" symetric of "NDGL"
!     If  .NOT.  : "-1" symetric of "2"  ; "NDGL+2" symetric of "NDGL-1"
        IF(NDGSAG.LE.0) THEN
          DO JF=1,IFIELD            ! THE LOOP OVER FIELD ***
            IF(LLPOLE) THEN           ! There are points at the poles
              ZNP=0.0 ; ZSP=0.0     
              DO JLON=1,NLOEN(1)            ! Compute average values
                ZNP=ZNP+ZFIELD(JLON,JF,1)/NLOEN(1)
                ZSP=ZSP+ZFIELD(JLON,JF,NDGL)/NLOEN(1)
              ENDDO
              DO JLON=0,NLOEN(1)+2          ! Set "0" and "NDGL+1"
                ZFIELD(JLON,JF,  0   )=ZNP
                ZFIELD(JLON,JF,NDGL+1)=ZSP
              ENDDO
              DO JGLSUR=2,NDGSUR            ! Loop over extra latitudes
                DO JLON=0,NLOEN(1-JGLSUR)+2   
                  ZFIELD(JLON,JF,1-JGLSUR)=ZFIELD(JLON,JF,JGLSUR-1)
                ENDDO
              ENDDO
              DO JGLSUR=2,NDGSUR            ! Loop over extra latitudes
                DO JLON=0,NLOEN(NDGL+JGLSUR)+2  
                  ZFIELD(JLON,JF,NDGL+JGLSUR)=ZFIELD(JLON,JF,NDGL+2-
     &             JGLSUR)
                ENDDO
              ENDDO
            ELSE                      ! There are not points at the poles
              DO JGLSUR=1,NDGSUR            ! Loop over extra latitudes
                DO JLON=0,NLOEN(1-JGLSUR)+2   
                  ZFIELD(JLON,JF,1-JGLSUR)=ZFIELD(JLON,JF,JGLSUR)
                ENDDO
              ENDDO
              DO JGLSUR=1,NDGSUR            ! Loop over extra latitudes
                DO JLON=0,NLOEN(NDGL+JGLSUR)+2  
                  ZFIELD(JLON,JF,NDGL+JGLSUR)=ZFIELD(JLON,JF,NDGL+1-
     &             JGLSUR)
                ENDDO
              ENDDO
            ENDIF
          ENDDO                     ! END LOOP OVER FIELD ***
        ENDIF

!*
!     3. BUFFERS.
!     -----------


        DO JJPCT=NDGSA,NSLBR
!        THE NEXT BLOCK IS NOT INDENTED (LOOP 301)
          IF(NSLBCT(3,JJPCT).EQ.1) THEN

!*    3.1   Reads the buffers

            IPCT=JJPCT
            IGPTSK=1
            IGL1=NSLBCT(1,IPCT)
            IGL2=NSLBCT(2,IPCT)
            IF(LLPOLE) THEN
              IGLST=MAX(0,IGL1)
              IGLEN=MIN(NDGL+1,IGL2)
            ELSE
              IGLST=MAX(1,IGL1)
              IGLEN=MIN(NDGL,IGL2)
            ENDIF
            IST  = NCIST(IGLST)
            IEND = NCIEND(IGLEN)
!           CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
!    &       GPPBUF,NLENGPPB,NSTAGPPB(IPCT),LIOGPP,
!    &       IST,IEND,NPCKFGP,NEXPBGP,ZGP)


!*    3.2   Fills the buffers 
            IROF=NSTABUF(IGLST)-1
            DO JGL =IGLST,IGLEN
              DO JLON=0,NLOEN(JGL)+2
                IROF=IROF+1
                IF(LNUDST)THEN
                  ZGP(IROF,MVUST+JSTEP-1 )=ZFIELD(JLON,1 ,JGL)
                ENDIF
                IF(LNUDSM)THEN
                  ZGP(IROF,MVUSM+JSTEP-1 )=ZFIELD(JLON,2 ,JGL)
                ENDIF
                IF(LNUDRM)THEN
                  ZGP(IROF,MVURM+JSTEP-1 )=ZFIELD(JLON,3 ,JGL)
                ENDIF
                IF(LNUDSD)THEN
                  ZGP(IROF,MVUSD+JSTEP-1 )=ZFIELD(JLON,4 ,JGL)
                ENDIF
              ENDDO
            ENDDO

!*    3.3   Writes the buffers

!           CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
!    &       GPPBUF,NLENGPPB,NSTAGPPB(IPCT),LIOGPP,
!    &       IST,IEND,NPCKFGP,NEXPBGP,ZGP)
          ENDIF
!        END OF UNINDENTED BLOCK (LOOP 301)
        ENDDO

!*
!     4. SPECTRAL FIELDS.
!     -------------------

!     Fields are read in global NSEFRE (total wave number) format
!     then converted to global NSPEC2G (zonal wave number) format
!     finally the local part is extracted by using NVAINDX

        IF(LNUDLP)THEN
          CALL FACILE(IREP,NULCL1,'SURF',1,
     &     'PRESSION  ',ZSP1,.TRUE.)
          WRITE(NULOUT,'(2X,''PRESSION'',
     &     '' READ FROM ARPEGE FILE'')')
          CALL SPREORD(1,ZSP1,ZSPECG)
          DO JSP=1,NSPEC2
            TNUDLP(JSP,JSTEP)=ZSPECG(NVAINDX(JSP))
          ENDDO
        ENDIF
        DO JLEV=1,NFLEVL
          ILEV=MYLEVS(JLEV)
          IF(LNUDTE)THEN
            CALL FACILE(IREP,NULCL1,'S',ILEV,
     &       'TEMPERATURE',ZSP1,.TRUE.)
            WRITE(NULOUT,'(2X,''TEMPERATURE LEV'',I3,
     &       '' READ FROM ARPEGE FILE'')') ILEV
            CALL SPREORD(1,ZSP1,ZSPECG)
            DO JSP=1,NSPEC2
              TNUDTE(JSP,JLEV,JSTEP)=ZSPECG(NVAINDX(JSP))
            ENDDO
          ENDIF
          IF(LNUDSH)THEN
            CALL FACILE(IREP,NULCL1,'S',ILEV,
     &       'HUMI.SPECIFI',ZSP1,.TRUE.)
            WRITE(NULOUT,'(2X,''HUMI.SPECIFI LEV'',I3,
     &       '' READ FROM ARPEGE FILE'')') ILEV
            CALL SPREORD(1,ZSP1,ZSPECG)
            DO JSP=1,NSPEC2
              TNUDSH(JSP,JLEV,JSTEP)=ZSPECG(NVAINDX(JSP))
            ENDDO
          ENDIF
          IF(LNUDVO)THEN
            CALL FACILE(IREP,NULCL1,'S',ILEV,
     &       'FONC.COURANT',ZSP1,.TRUE.)
            WRITE(NULOUT,'(2X,''FONC.COURANT LEV'',I3,
     &       '' READ FROM ARPEGE FILE'')') ILEV
            CALL SPREORD(1,ZSP1,ZSP2)
            DO JSP=1,NSPEC2
              TNUDVO(JSP,JLEV,JSTEP)=ZSP2(NVAINDX(JSP))*
     &         RLAPDI(NVALUE(JSP))
            ENDDO
          ENDIF
          IF(LNUDDI)THEN
            CALL FACILE(IREP,NULCL1,'S',ILEV,
     &       'POT.VITESSE',ZSP1,.TRUE.)
            WRITE(NULOUT,'(2X,''POT.VITESSE LEV'',I3,
     &       '' READ FROM ARPEGE FILE'')') ILEV
            CALL SPREORD(1,ZSP1,ZSP2)
            DO JSP=1,NSPEC2
              TNUDDI(JSP,JLEV,JSTEP)=ZSP2(NVAINDX(JSP))*
     &         RLAPDI(NVALUE(JSP))
            ENDDO
          ENDIF
          IF(LNUDSV)THEN
            DO JPASS=1,NFPASS
              WRITE(CLNOMS,'(''SCALAIRE.'',I3.3)')JPASS
              CALL FACILE(IREP,NULCL1,'S',ILEV,
     &         CLNOMS,ZSP1,.TRUE.)
              WRITE(NULOUT,'(2X,''SCALAIRE'',I3.3,'' LEV'',I3,
     &         '' READ FROM ARPEGE FILE'')') JPASS,ILEV
              CALL SPREORD(1,ZSP1,ZSPECG)
              DO JSP=1,NSPEC2
                TNUDSV(JSP,JLEV,JPASS,JSTEP)=ZSPECG(NVAINDX(JSP))
              ENDDO
            ENDDO
          ENDIF
        ENDDO


!*
!     5. FILE CLOSING.
!     ----------------


        CALL FAIRME (IREP,NULCL1,CLSTTF)

!      End of the loop on the analysis steps
      ENDDO

      RETURN
      END SUBROUTINE UPDNUDDM
