      SUBROUTINE SPECFITADM

      USE YOMDYN   , ONLY : NLOSP
      USE YOMCST   , ONLY : RG
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMFPC   , ONLY : RFPMXZ
      USE YOMMP    , ONLY : MYPROC   ,NSTRIN
      USE YOMLUN   , ONLY : NULOUT
      USE YOMXFU   , ONLY : LXFU     ,LXCLS    ,LREAXFU
      USE YOMDIM   , ONLY : NSPEC2   ,NFLEVL   ,NFPASS   ,LSPQ     ,
     &                      LSPL     ,LSPI     ,LSPA     ,NFLEVG
      USE YOMCT0   , ONLY : LELAM    ,LNHDYN
      USE YOMGEM   , ONLY : NGPTOT
      USE YOMMP    , ONLY : MYLEVS
      USE YOMAFN   , ONLY : CNSP     ,CNFIS    ,CNGFIS   ,CNRDST   ,
     &            CNST     ,CNDST    ,CNX2T    ,CNXX2T   ,CNXN2T   ,
     &            CNU      ,CNV      ,CNT      ,CNQ      ,CNW      ,
     &            CNS      ,CNCLF    ,CNSCVA   ,CNPSI    ,CNKHI    ,
     &            CNPD     ,CNVW     ,CNWWS   ,CNVD 
      USE YOMPHY   , ONLY : LMPHYS
      USE YOEPHY   , ONLY : LEPHYS

#ifdef DOC

!**** *SPECFITADM*  - spectral fit of dynamic fields from FA.
!                     and altitude correction on surface fields
!                     DM version of SPECFITASM.

!     Purpose.
!     --------
!        To spectrally fit the grid-point pre-processed dynamic data
!        and write them as spectral coefficients in file ARPEGE (or ALADIN),
!        so that SUSPEC (or SUESPEC) can be used after.
!        Altitude correction is done on surface fields which need it.

!**   Interface.
!     ----------
!        *CALL* *SPECFITADM*

!        Explicit arguments :
!        --------------------
!               None

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        ABOR1
!        Spectral transforms routines
!           REESPEDM,EREESPEDM,SPEREEDM,ESPEREEDM,UVSPEDM
!        Is called by SUINIF

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        K. YESSAD *METEO-FRANCE* after routines
!         SPECFITASM (prev. named SPECFITA) of RYAD EL KHATIB *METEO-FRANCE*
!         SUSPECADM and WRMLPPADM of MPP VALPARAISO team (*METEO-FRANCE*)

!     Modifications.
!     --------------
!        ORIGINAL : 97-06-12
!        Modified by K. YESSAD (OCT 1997): residual bugs corrections in DM code.
!        R. El Khatib : 97-12-24 : fully rewritten for efficiency of DM
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of .FALSE. in 'CALL SPEREEDM'.
!        R. El Khatib : 98-08-31 : adiabatic pp.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     IGPSP, ISPSP : pointers for gridpoint, spectral surface pressure     
!     IGPU , ISPUK : pointers for gridpoint zonal wind, spectral zonal wind or Khi     
!     IGPV , ISPVP : pointers for gridpoint meridional wind, spectral meridional wind or Psi     
!     IGPT , ISPT  : pointers for gridpoint, spectral temperature     
!     IGPQ , ISPQ  : pointers for gridpoint, spectral specific humidity     
!     IGPL , ISPL  : pointers for gridpoint, spectral liquid water     
!     IGPI , ISPI  : pointers for gridpoint, spectral solid water    
!     IGPA , ISPA  : pointers for gridpoint, spectral cloudiness     
!     IGPSV, ISPSV : pointers for gridpoint, spectral passive spectral scalars     
!     IGPPD, ISPPD : pointers for gridpoint, spectral NH pressure departure     
!     IGPVD, ISPVD : pointers for gridpoint, spectral NH vertical divergence     
!     IGPWW        : pointers for gridpoint half level true NH vertical velocity

!     ZREEL, ZSPEC : gridpoint, spectral working array

!     IGPOR, ZFTOR : pointers for gridpoint unfitted, gridpoint fitted interpolated orography
!     IGPFI, ZFTFI : pointers for gridpoint unfitted, gridpoint fitted output orography
!     ISPFI        : pointers for spectral output orography

!     ITSI, ITSO, ITDO : pointers for interpolated, output temperatures ; deep soil output temperature
!     IT2M, ITXX, ITNN : pointers for 2-meters, maxi and mini output temperatures  

!     IFLDGP : number of gridpoint fields to read
!     IFLDSP : number of spectral  fields to write
!     IFLDFT : number of gridpoint fields to write

      REAL,         ALLOCATABLE :: ZGPFIELDS(:,:), ZSPFIELDS(:,:)
      CHARACTER*4,  ALLOCATABLE :: CLGPPREF(:),CLFTPREF(:),CLSPPREF(:)
      CHARACTER*12, ALLOCATABLE :: CLGPSUFF(:),CLFTSUFF(:),CLSPSUFF(:)
      INTEGER,      ALLOCATABLE :: IGPLEV  (:),IFTLEV  (:),ISPLEV  (:)
      
      REAL,         ALLOCATABLE :: ZSPKHI(:,:), ZSPPSI(:,:)

      REAL ZFTOR(NGPTOT), ZFTFI(NGPTOT), ZGPFI(NGPTOT)
      REAL ZREEL(NGPTOT), ZDIF (NGPTOT), ZSPEC(NSPEC2)


!      -----------------------------------------------------------

!*       1.    SETUP ARRAYS AND DIMENSIONS
!              ---------------------------

!*       1.1    Find dimensions

      IFLDGP=0
      IFLDSP=0
      IFLDFT=0

!     interpolated orography
      IFLDGP=IFLDGP+1
      IFLDFT=IFLDFT+1 
      IF (LMPHYS.OR.LEPHYS) THEN
!       interpolated Ts, target Ts, target Td : 
        IFLDGP=IFLDGP+3
        IFLDFT=IFLDFT+3
      ENDIF
      IF (LXFU.AND.LXCLS.AND.LREAXFU) THEN
!       T2m, Tmin, Tmax :
        IFLDGP=IFLDGP+3
        IFLDFT=IFLDFT+3
      ENDIF

!     Ps, target orography, U, V, T : 
      IFLDGP=IFLDGP + 2 + 3*NFLEVL
      IFLDSP=IFLDSP + 2 + 3*NFLEVL
      IF (NFPASS.GT.0) THEN
        IFLDGP=IFLDGP+NFLEVL*NFPASS
        IFLDSP=IFLDSP+NFLEVL*NFPASS
      ENDIF
      IF (LSPQ) THEN
        IFLDGP=IFLDGP+NFLEVL
        IFLDSP=IFLDSP+NFLEVL
      ENDIF
      IF (LSPL) THEN
        IFLDGP=IFLDGP+NFLEVL
        IFLDSP=IFLDSP+NFLEVL
      ENDIF
      IF (LSPI) THEN
        IFLDGP=IFLDGP+NFLEVL
        IFLDSP=IFLDSP+NFLEVL
      ENDIF
      IF (LSPA) THEN
        IFLDGP=IFLDGP+NFLEVL
        IFLDSP=IFLDSP+NFLEVL
      ENDIF
      IF (LNHDYN) THEN
!       Pressure departure + Vertical velocity half levels
        IFLDGP=IFLDGP+NFLEVL+(NFLEVL+1)
!       Pressure departure + Vertical divergence
        IFLDSP=IFLDSP+2*NFLEVL
      ENDIF

      ALLOCATE(ZGPFIELDS(NGPTOT,IFLDGP))
      ALLOCATE(ZSPFIELDS(IFLDSP,NSPEC2))
      ALLOCATE(CLGPPREF(IFLDGP))
      ALLOCATE(CLFTPREF(IFLDFT))
      ALLOCATE(CLSPPREF(IFLDSP))
      ALLOCATE(CLGPSUFF(IFLDGP))
      ALLOCATE(CLFTSUFF(IFLDFT))
      ALLOCATE(CLSPSUFF(IFLDSP))
      ALLOCATE(IGPLEV(IFLDGP))
      ALLOCATE(IFTLEV(IFLDFT))
      ALLOCATE(ISPLEV(IFLDSP))


!*       1.2    Set up descriptors

!     Store fields as follows : 
!     1/fitted gridpoints
!     2/wind U&V or KHI&PSI
!     3/all others except half levels vertical velocity or full levels vertical divergence
!     4/half levels vertical velocity or full levels vertical divergence

      IPTGP=1
      IPTSP=1

!*       1.2.1    Fitted gridpoints

!     interpolated orography
      IGPOR = IPTGP
      CLGPPREF(IGPOR)=CNFIS(1:4)
      CLGPSUFF(IGPOR)=CNFIS(5:)
      IGPLEV  (IGPOR)=1 
      CLFTPREF(IGPOR)=CNGFIS(1:4)
      CLFTSUFF(IGPOR)=CNGFIS(5:)
      IFTLEV  (IGPOR)=1 
      IPTGP=IPTGP+1

!     interpolated surface temperature, output temperature, deep soil temperature
      IF (LMPHYS.OR.LEPHYS) THEN
        ITSI = IPTGP
        CLGPPREF(ITSI)=CNRDST(1:4)
        CLGPSUFF(ITSI)=CNRDST(5:)
        IGPLEV  (ITSI)=1 
        CLFTPREF(ITSI)=CNRDST(1:4)
        CLFTSUFF(ITSI)=CNRDST(5:)
        IFTLEV  (ITSI)=1 
        IPTGP=IPTGP+1
        ITSO = IPTGP
        CLGPPREF(ITSO)=CNST(1:4)
        CLGPSUFF(ITSO)=CNST(5:)
        IGPLEV  (ITSO)=1 
        CLFTPREF(ITSO)=CNST(1:4)
        CLFTSUFF(ITSO)=CNST(5:)
        IFTLEV  (ITSO)=1 
        IPTGP=IPTGP+1
        ITDO = IPTGP
        CLGPPREF(ITDO)=CNDST(1:4)
        CLGPSUFF(ITDO)=CNDST(5:)
        IGPLEV  (ITDO)=1 
        CLFTPREF(ITDO)=CNDST(1:4)
        CLFTSUFF(ITDO)=CNDST(5:)
        IFTLEV  (ITDO)=1 
        IPTGP=IPTGP+1

      ENDIF

!     T2m, Txx, Tnn :   
      IF (LXFU.AND.LXCLS.AND.LREAXFU) THEN
        IT2M = IPTGP
        CLGPPREF(IT2M)=CNX2T(1:4)
        CLGPSUFF(IT2M)=CNX2T(5:)
        IGPLEV  (IT2M)=1 
        CLFTPREF(IT2M)=CNX2T(1:4)
        CLFTSUFF(IT2M)=CNX2T(5:)
        IFTLEV  (IT2M)=1 
        IPTGP=IPTGP+1 
        ITXX = IPTGP
        CLGPPREF(ITXX)=CNXX2T(1:4)
        CLGPSUFF(ITXX)=CNXX2T(5:)
        IGPLEV  (ITXX)=1 
        CLFTPREF(ITXX)=CNXX2T(1:4)
        CLFTSUFF(ITXX)=CNXX2T(5:)
        IFTLEV  (ITXX)=1 
        IPTGP=IPTGP+1 
        ITNN = IPTGP
        CLGPPREF(ITNN)=CNXN2T(1:4)
        CLGPSUFF(ITNN)=CNXN2T(5:)
        IGPLEV  (ITNN)=1 
        CLFTPREF(ITNN)=CNXN2T(1:4)
        CLFTSUFF(ITNN)=CNXN2T(5:)
        IFTLEV  (ITNN)=1 
        IPTGP=IPTGP+1 
      ENDIF

      IF (IPTGP-1.NE.IFLDFT) THEN
        CALL ABOR1('SPECFITADM : INTERNAL ERROR')
      ENDIF

!     Index of first field to fit : 
      IGPFIRST=IPTGP


!*       1.2.2    Wind

!     U & Khi :   
      IGPU  = IPTGP
      ISPUK = IPTSP
      CLGPPREF(IGPU :IGPU +NFLEVL-1)='S   '
      CLSPPREF(ISPUK:ISPUK+NFLEVL-1)='S   '
      IGPLEV  (IGPU :IGPU +NFLEVL-1)=MYLEVS(1:NFLEVL) 
      ISPLEV  (ISPUK:ISPUK+NFLEVL-1)=MYLEVS(1:NFLEVL) 
      IF (.NOT.LELAM) THEN
        CLGPSUFF(IGPU :IGPU +NFLEVL-1)=CNU
        CLSPSUFF(ISPUK:ISPUK+NFLEVL-1)=CNPSI
      ELSE              
        CLGPSUFF(IGPU :IGPU +NFLEVL-1)=CNU
        CLSPSUFF(ISPUK:ISPUK+NFLEVL-1)=CNU
      ENDIF
      IPTGP=IPTGP+NFLEVL            
      IPTSP=IPTSP+NFLEVL            

!     V & Psi :   
      IGPV  = IPTGP
      ISPVP = IPTSP
      CLGPPREF(IGPV :IGPV +NFLEVL-1)='S   '
      CLSPPREF(ISPVP:ISPVP+NFLEVL-1)='S   '
      IGPLEV  (IGPV :IGPV +NFLEVL-1)=MYLEVS(1:NFLEVL) 
      ISPLEV  (ISPVP:ISPVP+NFLEVL-1)=MYLEVS(1:NFLEVL) 
      IF (.NOT.LELAM) THEN
        CLGPSUFF(IGPV :IGPV +NFLEVL-1)=CNV
        CLSPSUFF(ISPVP:ISPVP+NFLEVL-1)=CNKHI
      ELSE              
        CLGPSUFF(IGPV :IGPV +NFLEVL-1)=CNV
        CLSPSUFF(ISPVP:ISPVP+NFLEVL-1)=CNV
      ENDIF
      IPTGP=IPTGP+NFLEVL            
      IPTSP=IPTSP+NFLEVL            

!*       1.2.3    Others, but vertical velocity/divergence

!     Surface pressure : 
      IGPSP = IPTGP
      ISPSP = IPTSP
      CLGPPREF(IGPSP)=CNSP(1:4)
      CLSPPREF(ISPSP)=CNSP(1:4)
      CLGPSUFF(IGPSP)=CNSP(5:)
      CLSPSUFF(ISPSP)=CNSP(5:)
      IGPLEV  (IGPSP)=1 
      ISPLEV  (ISPSP)=1 
      IPTGP=IPTGP+1
      IPTSP=IPTSP+1

!     Output orography : 
      IGPFI = IPTGP
      ISPFI = IPTSP
      CLGPPREF(IGPFI)=CNGFIS(1:4)
      CLSPPREF(ISPFI)=CNFIS(1:4)
      CLGPSUFF(IGPFI)=CNGFIS(5:)
      CLSPSUFF(ISPFI)=CNFIS(5:)
      IGPLEV  (IGPFI)=1 
      ISPLEV  (ISPFI)=1 
      IPTGP=IPTGP+1
      IPTSP=IPTSP+1

!     Temperature : 
      IGPT = IPTGP
      ISPT = IPTSP
      CLGPPREF(IGPT:IGPT+NFLEVL-1)='S   '
      CLSPPREF(ISPT:ISPT+NFLEVL-1)='S   '
      IGPLEV  (IGPT:IGPT+NFLEVL-1)=MYLEVS(1:NFLEVL) 
      ISPLEV  (ISPT:ISPT+NFLEVL-1)=MYLEVS(1:NFLEVL) 
      CLGPSUFF(IGPT:IGPT+NFLEVL-1)=CNT
      CLSPSUFF(ISPT:ISPT+NFLEVL-1)=CNT
      IPTGP=IPTGP+NFLEVL            
      IPTSP=IPTSP+NFLEVL 
                 
!     Passive scalars : 
      IF (NFPASS.GT.0) THEN
        IGPSV = IPTGP
        ISPSV = IPTSP
        DO JVAR=1,NFPASS
          CLGPPREF(IPTGP:IPTGP+NFLEVL-1)='S   '
          CLSPPREF(IPTSP:IPTSP+NFLEVL-1)='S   '
          IGPLEV  (IPTGP:IPTGP+NFLEVL-1)=MYLEVS(1:NFLEVL) 
          ISPLEV  (IPTSP:IPTSP+NFLEVL-1)=MYLEVS(1:NFLEVL) 
          CLGPSUFF(IPTGP:IPTGP+NFLEVL-1)=CNSCVA(JVAR)
          CLSPSUFF(IPTSP:IPTSP+NFLEVL-1)=CNSCVA(JVAR)
          IPTGP=IPTGP+NFLEVL
          IPTSP=IPTSP+NFLEVL
        ENDDO
      ENDIF

!     Humidity : 
      IF (LSPQ) THEN
        IGPQ = IPTGP
        ISPQ = IPTSP
        CLGPPREF(IGPQ:IGPQ+NFLEVL-1)='S   '
        CLSPPREF(ISPQ:ISPQ+NFLEVL-1)='S   '
        IGPLEV  (IGPQ:IGPQ+NFLEVL-1)=MYLEVS(1:NFLEVL) 
        ISPLEV  (ISPQ:ISPQ+NFLEVL-1)=MYLEVS(1:NFLEVL) 
        CLGPSUFF(IGPQ:IGPQ+NFLEVL-1)=CNQ
        CLSPSUFF(ISPQ:ISPQ+NFLEVL-1)=CNQ
        IPTGP=IPTGP+NFLEVL
        IPTSP=IPTSP+NFLEVL            
      ENDIF

!     Liquid water : 
      IF (LSPL) THEN
        IGPL = IPTGP
        ISPL = IPTSP
        CLGPPREF(IGPL:IGPL+NFLEVL-1)='S   '
        CLSPPREF(ISPL:ISPL+NFLEVL-1)='S   '
        IGPLEV  (IGPL:IGPL+NFLEVL-1)=MYLEVS(1:NFLEVL) 
        ISPLEV  (ISPL:ISPL+NFLEVL-1)=MYLEVS(1:NFLEVL) 
        CLGPSUFF(IGPL:IGPL+NFLEVL-1)=CNW
        CLSPSUFF(ISPL:ISPL+NFLEVL-1)=CNW
        IPTGP=IPTGP+NFLEVL
        IPTSP=IPTSP+NFLEVL            
      ENDIF

!     Ice : 
      IF (LSPI) THEN
        IGPI = IPTGP
        ISPI = IPTSP
        CLGPPREF(IGPI:IGPI+NFLEVL-1)='S   '
        CLSPPREF(ISPI:ISPI+NFLEVL-1)='S   '
        IGPLEV  (IGPI:IGPI+NFLEVL-1)=MYLEVS(1:NFLEVL) 
        ISPLEV  (ISPI:ISPI+NFLEVL-1)=MYLEVS(1:NFLEVL) 
        CLGPSUFF(IGPI:IGPI+NFLEVL-1)=CNS
        CLSPSUFF(ISPI:ISPI+NFLEVL-1)=CNS
        IPTGP=IPTGP+NFLEVL
        IPTSP=IPTSP+NFLEVL            
      ENDIF

!     Cloud fraction : 
      IF (LSPA) THEN
        IGPA = IPTGP
        ISPA = IPTSP
        CLGPPREF(IGPA:IGPA+NFLEVL-1)='S   '
        CLSPPREF(ISPA:ISPA+NFLEVL-1)='S   '
        IGPLEV  (IGPA:IGPA+NFLEVL-1)=MYLEVS(1:NFLEVL) 
        ISPLEV  (ISPA:ISPA+NFLEVL-1)=MYLEVS(1:NFLEVL) 
        CLGPSUFF(IGPA:IGPA+NFLEVL-1)=CNCLF
        CLSPSUFF(ISPA:ISPA+NFLEVL-1)=CNCLF
        IPTGP=IPTGP+NFLEVL
        IPTSP=IPTSP+NFLEVL            
      ENDIF

!     Pressure departure : 
      IF (LNHDYN) THEN
        IGPPD = IPTGP
        ISPPD = IPTSP
        CLGPPREF(IGPPD:IGPPD+NFLEVL-1)='S   '
        CLSPPREF(ISPPD:ISPPD+NFLEVL-1)='S   '
        IGPLEV  (IGPPD:IGPPD+NFLEVL-1)=MYLEVS(1:NFLEVL) 
        ISPLEV  (ISPPD:ISPPD+NFLEVL-1)=MYLEVS(1:NFLEVL) 
        CLGPSUFF(IGPPD:IGPPD+NFLEVL-1)=CNPD
        CLSPSUFF(ISPPD:ISPPD+NFLEVL-1)=CNPD
        IPTGP=IPTGP+NFLEVL
        IPTSP=IPTSP+NFLEVL            
      ENDIF


!*       1.2.4    Vertical velocity/divergence

      IF (LNHDYN) THEN
!       Current "full levels" vertical velocity represent actually upper half levels :
        IGPWW = IPTGP
        ISPVD = IPTSP
        CLGPPREF(IGPWW:IGPWW+NFLEVL-1)='S   '
        CLSPPREF(ISPVD:ISPVD+NFLEVL-1)='S   '
        IGPLEV  (IGPWW:IGPWW+NFLEVL-1)=MYLEVS(1:NFLEVL) 
        ISPLEV  (ISPVD:ISPVD+NFLEVL-1)=MYLEVS(1:NFLEVL) 
        CLGPSUFF(IGPWW:IGPWW+NFLEVL-1)=CNVW
        CLSPSUFF(ISPVD:ISPVD+NFLEVL-1)=CNVD
        IPTGP=IPTGP+NFLEVL
        IPTSP=IPTSP+NFLEVL            
!       Describe bottom half level vertical velocity :
        IF (MYLEVS(NFLEVL).EQ.NFLEVG) THEN
          CLGPPREF(IPTGP)=CNWWS(1:4)
          IGPLEV(IPTGP)=1 
          CLGPSUFF(IPTGP)=CNWWS(5:)
        ELSE
          CLGPPREF(IPTGP)='S   '
          IGPLEV(IPTGP)=MYLEVS(NFLEVL) + 1 
          CLGPSUFF(IPTGP)=CNVW
        ENDIF
        IPTGP=IPTGP+1
      ENDIF


      IF (IPTGP-1.NE.IFLDGP) THEN
        CALL ABOR1('SPECFITADM : INTERNAL ERROR')
      ENDIF
      IF (IPTSP-1.NE.IFLDSP) THEN
        CALL ABOR1('SPECFITADM : INTERNAL ERROR')
      ENDIF





!*       2.    READ AND DISTRIBUTE GRID-POINT PRE-PROCESSED FIELDS
!              ---------------------------------------------------

      IFILE=5      
      CALL RDPXFA(ZGPFIELDS,CLGPPREF,IGPLEV,CLGPSUFF,IFLDGP,IFILE)





!*       3.    PRE-COMPUTATIONS
!              ----------------


!*       3.1     Convert Ps into Ln(Ps)

      IF (NLOSP.EQ.0) THEN
        DO JROF=1,NGPTOT
          ZGPFIELDS(JROF,IGPSP)=LOG(ZGPFIELDS(JROF,IGPSP))
        ENDDO
      ENDIF

!*       3.2     Convert NH half level vertical velocity into pseudo-vertical divergence

      IF (LNHDYN) THEN
        DO JLEV=1,NFLEVL
          ZREEL(1:NGPTOT)=-RG*(ZGPFIELDS(1:NGPTOT,IGPWW+JLEV  )-
     &                          ZGPFIELDS(1:NGPTOT,IGPWW+JLEV-1))
          ZGPFIELDS(1:NGPTOT,IGPWW+JLEV-1)=ZREEL(1:NGPTOT)
        ENDDO
      ENDIF




!*       4.    SPECTRAL FITS OF DYNAMIC FIELDS
!              -------------------------------



      IF (.NOT.LELAM) THEN
!       Transform wind into spectral Psi, Khi :  
        ALLOCATE(ZSPKHI(NFLEVL,NSPEC2))
        ALLOCATE(ZSPPSI(NFLEVL,NSPEC2))
        CALL UVSPEDM(ZSPPSI,ZSPKHI,ZGPFIELDS(1,IGPU),ZGPFIELDS(1,IGPV),
     &   NFLEVL,NFLEVL,2)
!       Fit everything :
        ZGPFI(1:NGPTOT)=ZGPFIELDS(1:NGPTOT,IGPFI)
        CALL REESPEDM(IFLDSP,IFLDSP,ZSPFIELDS,ZGPFIELDS(1,IGPFIRST))
!       Gridpoint output orography after fit : 
        DO JS=1,NSPEC2
          ZSPEC(1:NSPEC2)=ZSPFIELDS(ISPFI,1:NSPEC2)
        ENDDO
        CALL SPEREEDM(1,1,ZSPEC,ZFTFI)
!       Gridpoint interpolated orography after fit : 
        ZREEL(1:NGPTOT)=ZGPFIELDS(1:NGPTOT,IGPOR)
        CALL REESPEDM(1,1,ZSPEC,ZREEL)
        CALL SPEREEDM(1,1,ZSPEC,ZFTOR)
!       overwrite fitted wind by spectral Psi, Khi :
        DO JLEV=1,NFLEVL
          DO JS=1,NSPEC2
            ZSPFIELDS(ISPUK-1+JLEV,JS)=ZSPKHI(JLEV,JS)
            ZSPFIELDS(ISPVP-1+JLEV,JS)=ZSPPSI(JLEV,JS)
          ENDDO
        ENDDO
        DEALLOCATE(ZSPKHI)
        DEALLOCATE(ZSPPSI)
      ELSE
!       Fit everything :
        ZGPFI(1:NGPTOT)=ZGPFIELDS(1:NGPTOT,IGPFI)
        CALL EREESPEDM(IFLDSP,IFLDSP,ZSPFIELDS,ZGPFIELDS(1,IGPFIRST))
!       Gridpoint output orography after fit : 
        DO JS=1,NSPEC2
          ZSPEC(1:NSPEC2)=ZSPFIELDS(ISPFI,1:NSPEC2)
        ENDDO
        CALL ESPEREEDM(1,1,ZSPEC,ZFTFI)
!       Gridpoint interpolated orography after fit : 
        ZREEL(1:NGPTOT)=ZGPFIELDS(1:NGPTOT,IGPOR)
        CALL EREESPEDM(1,1,ZSPEC,ZREEL)
        CALL ESPEREEDM(1,1,ZSPEC,ZFTOR)
      ENDIF



!*       5.    OROGRAPHY CORRECTIONS
!              ---------------------

      ZDTSGDZ=RDTDZ1/RG

!*       5.1   Correct interpolated temperature

      ZDIF(1:NGPTOT)=ZFTOR(1:NGPTOT)-ZGPFIELDS(1:NGPTOT,IGPOR)
      ZDIFMAX=0.
      DO JROF=1,NGPTOT
        ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIF(JROF)))
      ENDDO
      WRITE (NULOUT,FMT='(
     & '' DM-LOCAL MAX. DIFFERENCE BETWEEN FITTED'',
     & '' AND UNFITTED INTERPOLATED OROGRAPHIES :  '',
     & F9.2, '' J/kg '')') ZDIFMAX
      WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     & F9.2,'' J/kg '')') RFPMXZ
      IF (ZDIFMAX.GT.RFPMXZ) THEN
        WRITE (NULOUT,FMT='('' TOO MUCH DIFFERENCE >> '',
     &  ''INCREASE RFPMXZ IN NAMELIST NAMFPC '')')
        CALL ABOR1('SPECFITADM : ABOR1 CALLED')
      ELSE
        IF (LMPHYS.OR.LEPHYS) THEN
          DO JROF=1,NGPTOT
            ZGPFIELDS(JROF,ITSI)=ZGPFIELDS(JROF,ITSI)+ZDTSGDZ*ZDIF(JROF)
          ENDDO
        ENDIF
      ENDIF


!*       5.2   Correct output temperatures

      ZDIF(1:NGPTOT)=ZFTFI(1:NGPTOT)-ZGPFI(1:NGPTOT)
      ZDIFMAX=0.
      DO JROF=1,NGPTOT
        ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIF(JROF)))
      ENDDO
      WRITE (NULOUT,FMT='(
     & '' DM-LOCAL MAX. DIFFERENCE BETWEEN FITTED'',
     & '' AND UNFITTED OUTPUT OROGRAPHIES :  '',
     & F9.2, '' J/kg '')') ZDIFMAX
      WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     & F9.2,'' J/kg '')') RFPMXZ
      IF (ZDIFMAX.GT.RFPMXZ) THEN
        WRITE (NULOUT,FMT='('' TOO MUCH DIFFERENCE >> '',
     &  ''INCREASE RFPMXZ IN NAMELIST NAMFPC '')')
        CALL ABOR1('SPECFITADM : ABOR1 CALLED')
      ELSE
        IF (LMPHYS.OR.LEPHYS) THEN
          DO JROF=1,NGPTOT
            ZGPFIELDS(JROF,ITSO)=ZGPFIELDS(JROF,ITSO)+ZDTSGDZ*ZDIF(JROF)
            ZGPFIELDS(JROF,ITDO)=ZGPFIELDS(JROF,ITDO)+ZDTSGDZ*ZDIF(JROF)
          ENDDO
        ENDIF
        IF (LXFU.AND.LXCLS.AND.LREAXFU) THEN
          DO JROF=1,NGPTOT
            ZGPFIELDS(JROF,IT2M)=ZGPFIELDS(JROF,IT2M)+ZDTSGDZ*ZDIF(JROF)
            ZGPFIELDS(JROF,ITXX)=ZGPFIELDS(JROF,ITXX)+ZDTSGDZ*ZDIF(JROF)
            ZGPFIELDS(JROF,ITNN)=ZGPFIELDS(JROF,ITNN)+ZDTSGDZ*ZDIF(JROF)
          ENDDO
        ENDIF
      ENDIF


!*       5.3     Non-fatal test on fitted orographies and final transfer

      ZDIF(1:NGPTOT)=ZFTFI(1:NGPTOT)-ZFTOR(1:NGPTOT)
      ZDIFMAX=0.
      DO JROF=1,NGPTOT
        ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIF(JROF)))
      ENDDO
      WRITE (NULOUT,FMT='(
     & '' DM-LOCAL MAX. DIFFERENCE BETWEEN FITTED OUTPUT'',
     & '' AND FITTED INTERPOLATED OROGRAPHIES :  '',
     & F9.2, '' J/kg '')') ZDIFMAX

      ZGPFIELDS(1:NGPTOT,IGPOR)=ZFTOR(1:NGPTOT)




!*       6.    RESUME AND WRITE OUT GRID-POINT/SPECTRAL PRE-PROCESSED FIELDS
!              -------------------------------------------------------------

      IFILE=5
      CALL WRPXFA(ZGPFIELDS,CLFTPREF,IFTLEV,CLFTSUFF,IFLDFT,
     &            ZSPFIELDS,CLSPPREF,ISPLEV,CLSPSUFF,IFLDSP,IFILE)

      DEALLOCATE(ZGPFIELDS)
      DEALLOCATE(ZSPFIELDS)
      DEALLOCATE(CLGPPREF)
      DEALLOCATE(CLFTPREF)
      DEALLOCATE(CLSPPREF)
      DEALLOCATE(CLGPSUFF)
      DEALLOCATE(CLFTSUFF)
      DEALLOCATE(CLSPSUFF)
      DEALLOCATE(IGPLEV)
      DEALLOCATE(IFTLEV)
      DEALLOCATE(ISPLEV)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPECFITADM
