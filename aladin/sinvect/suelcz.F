      SUBROUTINE SUELCZ

!**** *SUELCZ*   - Routine to initialize Lanczos common variables

!     Purpose.
!     --------
!           Initialize Lanczos control common
!**   Interface.
!     ----------
!        *CALL* *SUELCZ

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YOMLCZ

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Authors.
!     -------
!        Roberto Buizza  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-02-26
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!                    R Buizza : 94-11-02 To avoid memory overwriting
!                    F Bouttier 96-02-06 Manage LBACKG
!                    R Buizza : 96-01-30 More norm choices (NLANNORM)
!                    R Buizza : 96-02-15 Add possibility to have different
!                                        norms at t0 and t1 by use of CN0
!                    R Buizza : 96-03-05 Add weight for q-term if total
!                                        energy norm is used
!                    J Barkmeijer: 97-2-14 Add switch LJACDAV to run the
!                                          Jacobi-Davidson scheme
!                    C Fischer: 98-04-22 Implement for Aladin
!     -----------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0   , ONLY : NCONF    ,LMESSP   ,LBACKG   ,LELAM    ,
     &            LCRAYPVP
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCST   , ONLY : RPI
      USE YOMLCZ   , ONLY : RLANBUF  ,CFLAN    ,NITERL   ,NWEIGL   ,
     &            NLANCOUNT,NLANTYPE ,NLANNORM ,NEIGEVO  ,NLEVMIN  ,
     &            NLEVMAX  ,NWTRMIN0 ,NWTRMAX0 ,NWTRMIN1 ,NWTRMAX1 ,
     &            NFLAN    ,NBLLAN   ,NEWNORMT0,NINNER   ,NJDSTOP  ,
     &            XKAPA    ,ALAT1    ,ALON1    ,ALAT3    ,ALON3    ,
     &            COEQTERM ,COENEWQTERM,LANCZOS  ,LEVOLC   ,LSCALC   ,
     &            LOCNORM  ,LSPTRLC0 ,LSPTRLC1 ,LIOLAN   ,LSELU    ,
     &            LSELV    ,LSELT    ,LSELQ    ,LSELSP   ,LNEWNORMT0,
     &            LJACDAV  ,MEMBFGS  ,GREDBFGS
      USE YOMIOS   , ONLY : LTRACEIO
      USE YOMCVA   , ONLY : NVADIM
      USE YOMGRB   , ONLY : NSEC1
      USE YEMGEO   , ONLY : ELON1    ,ELAT1    ,ELON2    ,ELAT2

      IMPLICIT LOGICAL(L)
#include "namlcz.h"
!     ------------------------------------------------------------------

!*    1. Set default values.
!     ----------------------

!     1.1 Set implicit default values

      LANCZOS=.TRUE.
      LJACDAV=.FALSE.
      LEVOLC=.TRUE.
      LSCALC=.FALSE.
      LSPTRLC0=.FALSE.
      LSPTRLC1=.FALSE.
      NITERL=100
      NLANTYPE=1
      NLANCOUNT=0
      NEIGEVO=35
      XKAPA=0.01
      MEMBFGS=50
      GREDBFGS=0.1

!     Define the norm:
!     NLANNORM = 1 for total-energy norm at t0
!                2 for kin-energy   norm at t0
!                3 for vor-2        norm at t0
!                4 for psi-2        norm at t0
!                5 for rot-kin ener norm at t0

      NLANNORM=1

!     Define coefficient in fron of the q-term in the total
!     energy computation

      COEQTERM=0.0

!     Define variables to confine the norm conputation.
!     The area is defined :
!     - vertically: by the min (NLEVMIN) and max (NMAXLEV) level number
!       (the top of the atm has lev=1, the surface level lev=NFLEV);
!     - horizontally: it is defined by the NW (point 1) and the SE
!       (point 3) corners.
!     So we have: - by the south (ALAT3) and the north (ALAT1) latitude
!                 - by the west (ALON1) and the east (ALON3) longitude
!     (Greenwich has lon=0.0, and the long goes from 0.0 to 360.0;
!     - by variable type : Uwind, Vwind, T, Q, Ps.

      LOCNORM=.FALSE.
      ALAT1=90.0
      ALAT3=0.0
      ALON3=359.9
      ALON1=0.0
      NLEVMIN=1
      NLEVMAX=NFLEVG
      LSELU=.TRUE.
      LSELV=.TRUE.
      LSELT=.TRUE.
      LSELQ=.TRUE.
      LSELSP=.TRUE.

!     Define variables to truncate the state vector in spectral space
!     Spectral components with total wave number outside 
!     the window defined by NWTRMIN and NWTRMAX are set to zero 
!     (<NWTRMIN or >NWTRMAX)

      NWTRMIN0=0
      NWTRMAX0=NSMAX

      NWTRMIN1=0
      NWTRMAX1=NSMAX

!     Define whether to change the norm at initial time

      LNEWNORMT0=.FALSE.

!     Define the new norm at initial time:
!     NEWNORMT0= 1 for total-energy norm at t0
!                2 for kin-energy   norm at t0
!                3 for vor-2        norm at t0
!                4 for psi-2        norm at t0
!                5 for rot-kin ener norm at t0

      NEWNORMT0=1 

!     Define coefficient in front of the q-term in the total
!     energy computation

      COENEWQTERM=0.0

!*    1.2 Modify default values according to LECMWF

      IF (LECMWF) THEN
        LOCNORM=.TRUE.
        ALAT3=30.0

!       To avoid the possibility of memory overwriting when computing
!       the most unstable perturbations using the Lanczos code,
!       the number of wanted eigenvectors have been set equal to the 
!       number of iterations (in any case, NWEIGL works in the Lanczos 
!       code only when XKAPA is equal to the accuracy of the machine) 
!       (R Buizza 02-11-94).

!       NWEIGL=65

        NWEIGL=NITERL
      ELSE
        LEVOLC=.FALSE.
        NWEIGL=50
        NEIGEVO=5
      ENDIF
      IF (LMESSP.OR.(.NOT.LCRAYPVP)) THEN
        LIOLAN=.FALSE.
      ELSE
        LIOLAN=.TRUE.
        CFLAN='miolan'
      ENDIF

!     -----------------------------------------------------------------

!*    2. Read Namelist
!     ----------------

      CALL POSNAM(NULNAM,'NAMLCZ')
      READ(NULNAM,NAMLCZ)

      IF (LECMWF) THEN

!       To avoid the possibility of memory overwriting when computing
!       the most unstable perturbations using the Lanczos code,
!       the number of wanted eigenvectors have been set equal to the 
!       number of iterations (in any case, NWEIGL works in the Lanczos 
!       code only when XKAPA is equal to the accuracy of the machine) 
!       (R Buizza 02-11-94).

        NWEIGL=NITERL
      ENDIF

!       Check LBACKG in YOMCT0 (F Bouttier 96-02-06)
      IF ((.NOT.LBACKG).AND.
     &    (ABS(NCONF)/100.EQ.6).AND.(NLANTYPE.GT.1)) THEN
        WRITE(NULOUT,*) 'WARNING:LBACKG inconsistent, set to .T.'
        LBACKG=.TRUE.
      ENDIF

!       Check for Aladin boundaries (C+I domain only)
      IF (LELAM.AND.LOCNORM) THEN
        ZZALON1=ALON1
        ZZALON3=ALON3
        IF (ZZALON1.LT.0) ZZALON1=ZZALON1+360.
        IF (ZZALON3.LT.0) ZZALON3=ZZALON3+360.
        ZZALAT1=ALAT1
        ZZALAT3=ALAT3
        ZZELON1=ELON1*180./RPI
        ZZELON2=ELON2*180./RPI
        IF (ZZELON1.LT.0) ZZELON1=ZZELON1+360.
        IF (ZZELON2.LT.0) ZZELON2=ZZELON2+360.
        ZZELAT1=ELAT1*180./RPI
        ZZELAT2=ELAT2*180./RPI
        LLBWEST=((ZZELON1.LE.ZZALON1).AND.((ZZALON1-ZZELON1).LT.180.)
     &    .OR.   (ZZELON1.GE.ZZALON1).AND.((ZZELON1-ZZALON1).GT.180.))
        LLBEAST=((ZZELON2.GE.ZZALON3).AND.((ZZELON2-ZZALON3).LT.180.)
     &    .OR.   (ZZELON2.LE.ZZALON3).AND.((ZZALON3-ZZELON2).GT.180.))
        LLBNORTH=(ZZELAT2.GE.ZZALAT1)
        LLBSOUTH=(ZZELAT1.LE.ZZALAT3)
        IF (.NOT.LLBWEST) THEN
          WRITE(NULOUT,*) 'GRIDPOINT PROJECTION EXCEEDS THE WESTERN ',
     &     'EDGE OF THE ALADIN DOMAIN'
          WRITE(NULOUT,*) 'ELON1 = ',ELON1,' ALON1 = ',ALON1
          CALL ABOR1('SUELCZ: WRONG ALON1 OR ELON1')
        ENDIF
        IF (.NOT.LLBEAST) THEN
          WRITE(NULOUT,*) 'GRIDPOINT PROJECTION EXCEEDS THE EASTERN ',
     &     'EDGE OF THE ALADIN DOMAIN'
          WRITE(NULOUT,*) 'ELON2 = ',ELON2,' ALON3 = ',ALON3
          CALL ABOR1('SUELCZ: WRONG ALON3 OR ELON2')
        ENDIF
        IF (.NOT.LLBNORTH) THEN
          WRITE(NULOUT,*) 'GRIDPOINT PROJECTION EXCEEDS THE NORTHERN ',
     &     'EDGE OF THE ALADIN DOMAIN'
          WRITE(NULOUT,*) 'ELAT2 = ',ELAT2,' ALAT1 = ',ALAT1
          CALL ABOR1('SUELCZ: WRONG ALAT1 OR ELAT2')
        ENDIF
        IF (.NOT.LLBSOUTH) THEN
          WRITE(NULOUT,*) 'GRIDPOINT PROJECTION EXCEEDS THE SOUTHERN ',
     &     'EDGE OF THE ALADIN DOMAIN'
          WRITE(NULOUT,*) 'ELAT1 = ',ELAT1,' ALAT3 = ',ALAT3
          CALL ABOR1('SUELCZ: WRONG ALAT3 OR ELAT1')
        ENDIF
      ELSEIF (LELAM.AND.(.NOT.LOCNORM).AND.(NCONF.EQ.601)) THEN
        WRITE(NULOUT,*) 'GRIDPOINT PROJECTION ON THE WHOLE ALADIN ',
     &     'DOMAIN'
        ALON1=ELON1*180./RPI
        ALON3=ELON2*180./RPI
        ALAT1=ELAT2*180./RPI
        ALAT3=ELAT1*180./RPI
! the line below will not be activated presently (cf)
        IF (LOCNORM) LOCNORM=.TRUE.
      ENDIF

!     -----------------------------------------------------------------

!*    3. Print final values.
!     ----------------------

      WRITE(NULOUT,'('' >> Sub SUELCZ ,,'')')
      WRITE(NULOUT,'('' Lanczos variables in common YOMLCZ'')')
      WRITE(NULOUT,'('' Max num iterations        = '',I10)') NITERL
      WRITE(NULOUT,'('' Max num wanted eig        = '',I10)') NWEIGL
      WRITE(NULOUT,'('' Lanczos iter counter      = '',I10)') NLANCOUNT
      WRITE(NULOUT,'('' Accept eigv precision     = '',E26.20)') XKAPA
      WRITE(NULOUT,'('' Integr (TL+AD=1, +COVAR=2, COVAR=3)= ''
     &            ,I10)') NLANTYPE
      WRITE(NULOUT,'('' Number of TL evolution    = '',I10)') NEIGEVO
      WRITE(NULOUT,'('' Norm definition NLANNORM: 1 for Tot energy'')')
      WRITE(NULOUT,'(''                           2     Kin energy'')')
      WRITE(NULOUT,'(''                           3     vor-Square'')')
      WRITE(NULOUT,'(''                           4     psi-Square'')')
      WRITE(NULOUT,'(''                           5     rot-kin en'')')
      WRITE(NULOUT,'(''                 NLANNORM= '',I10)') NLANNORM
      WRITE(NULOUT,'('' Coeff for q-term in tot-en= '',E26.20)') 
     &            COEQTERM
      WRITE(NULOUT,'('' Compute the unstable pertur = '',L1)') LANCZOS
      WRITE(NULOUT,'('' Write basic/TL evolution    = '',L1)') LEVOLC
      WRITE(NULOUT,'('' Write the scal prod weight  = '',L1)') LSCALC
      WRITE(NULOUT,'('' Localize the norm computat  = '',L1)') LOCNORM
      WRITE(NULOUT,'('' Spectr trunc at initial time = '',L1)') LSPTRLC0
      WRITE(NULOUT,'('' Spectr trunc at final time   = '',L1)') LSPTRLC1
      WRITE(NULOUT,'('' Re-define the norm at t0 = '',L1)') LNEWNORMT0
      IF(LIOLAN) THEN
        WRITE(NULOUT,'('' Lanczos workfile name   = '',A)') CFLAN
      ENDIF   
      IF(LOCNORM) THEN
        WRITE(NULOUT,'('' Lat area limit ALAT1,ALAT3='',2(1X,E12.5))')
     &   ALAT1,ALAT3
        WRITE(NULOUT,'('' Lon area limit ALON1,ALON3='',2(1X,E12.5))')
     &   ALON1,ALON3
        WRITE(NULOUT,'('' Min-max vert lev NLEVMIN,MAX='',2(1X,I5))')
     &   NLEVMIN,NLEVMAX
        ALAT1=ALAT1*RPI/180.
        ALAT3=ALAT3*RPI/180.
        ALON1=ALON1*RPI/180.
        ALON3=ALON3*RPI/180.
      ENDIF

      IF(LSPTRLC0) THEN
        WRITE(NULOUT,'('' Min-max total wave num t=0 ='',2(1X,I4))')
     &   NWTRMIN0, NWTRMAX0
      ENDIF

      IF(LSPTRLC1) THEN
        WRITE(NULOUT,'('' Min-max total wave num tend ='',2(1X,I4))')
     &   NWTRMIN1, NWTRMAX1
      ENDIF

      IF(LNEWNORMT0) THEN
        WRITE(NULOUT,'('' New norm at t0 - NEWNORMT0 ='',1(1X,I4))')
     &   NEWNORMT0
        WRITE(NULOUT,'('' Coeff for q-term in tot-en= '',E26.20)') 
     &   COENEWQTERM
      ENDIF
!     -----------------------------------------------------------------

!*    4. Open workfile
!     ----------------

      IF(LIOLAN) THEN
        NBLLAN=((NVADIM-1)/512+1)*512
        IMAXRECS=NITERL+2
        IUSERS  =1
        CALL MIOOPEN(CFLAN,NFLAN,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ELSEIF(NCONF/100.EQ.6) THEN
        NBLLAN=0
        ALLOCATE(RLANBUF(NVADIM,NITERL+2))
        WRITE(NULOUT,9990) 'RLANBUF  ',SIZE(RLANBUF  ),SHAPE(RLANBUF  )
      ENDIF   

!     5. Redine some parameter of GRIB sector 1 for write SVs in
!        GRIB format


!        NSEC1(42) = singular vector number (to be set later in NALAN1
!                    when writing the SVs)
!        NSEC1(43) = number of iterations (NITERL from NAMLCZ)
!        NSEC1(44) = number of SVs computed (to be set later in NALAN1
!                    after call to LANCZOS code)
!        NSEC1(45) = norm used at initial time (NEWNORMT0 from YOMLCZ)
!        NSEC1(46) = norm used at final time (NLANNORM from YOMLCZ)
!        NSEC1(47) = mutiplication factor to convert lat-lon and xkapa
!                    from real to integer (set to 1000000)
!        NSEC1(48) = lat in deg of NW corner of LPO area multiplied by NSEC1(47)
!                    (NSEC1(47)*ALAT1 from YOMLCZ)
!        NSEC1(49) = lon in deg of NW corner of LPO area multiplied by NSEC1(47)
!                    (NSEC1(47)*ALAT1 from YOMLCZ)
!        NSEC1(50) = lat in deg of SE corner of LPO area multiplied by NSEC1(47)
!                    (NSEC1(47)*ALAT1 from YOMLCZ)
!        NSEC1(51) = lon in deg of SE corner of LPO area multiplied by NSEC1(47)
!                    (NSEC1(47)*ALAT1 from YOMLCZ)
!        NSEC1(52) = accuracy  multiplied by NSEC1(47)
!                    (NSEC1(47)*XKAPA from YOMLCZ)
!        NSEC1(53) = number of SVs evolved (NEIGEVO from YOMLCZ)
!        NSEC1(54-55) = they are used to store the ritz numbers (set in
!                       NALAN1). Given RITZ, then:
!                       NSEC1(54)=NINT( LOG10(RITZ)-5 )
!                       NSEC1(55)=NINT( RITZ/( EXP(LOG(10.)*NSEC1(54) )
!                       Thus: RITZ=NSEC1(55)*EXP( LOG(10.)*NSEC1(54) )

      IF (NCONF.EQ.601) THEN
        NSEC1(42)=0
        NSEC1(43)=NITERL
        NSEC1(44)=0
        NSEC1(45)=NEWNORMT0
        NSEC1(46)=NLANNORM
        NSEC1(47)=10000
        NSEC1(48)=INT(NSEC1(47)*ALAT1*180./RPI)
        NSEC1(49)=INT(NSEC1(47)*ALON1*180./RPI)
        NSEC1(50)=INT(NSEC1(47)*ALAT3*180./RPI)
        NSEC1(51)=INT(NSEC1(47)*ALON3*180./RPI)
        NSEC1(52)=INT(NSEC1(47)*XKAPA)
        NSEC1(53)=NEIGEVO
        NSEC1(54)=0
        NSEC1(55)=0
      ENDIF
!     ------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     
      RETURN
      END SUBROUTINE SUELCZ
