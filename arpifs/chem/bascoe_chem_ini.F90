SUBROUTINE BASCOE_CHEM_INI(YGFL)

!**   DESCRIPTION 
!     ----------
!
!   BASCOE routine for IFS chemistry : Initialization of chem-rates lookup-table
!       and photolysis lookup-table
!
!
!
!**   INTERFACE.
!     ----------
!          *BASCOE_CHEM_INI* IS CALLED FROM *CHEM_INIT*.
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!        Simon Chabrillat   *BIRA*
!        This source code is based on BASCOE

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2014-02-01



USE YOM_YGFL , ONLY : TYPE_GFLD
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK



IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------


! * LOCAL 
TYPE(TYPE_GFLD),INTENT(INOUT)   :: YGFL
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE


!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BASCOE_CHEM_INI',0,ZHOOK_HANDLE )

! Some checking
 CALL TRACER_IDX_CHECK_BASCOE(YGFL)
 
  ! Prepare / read in photolysis table
 CALL BASCOE_J_TABLES_READ

  ! Prepare strat. aerosol particle size distribution 
 CALL BASCOE_SETBIN
 
 ! SAGE initialization
 CALL BASCOE_SAGE_INIT

 ! Tropopause pressure level initialization
 CALL BASCOE_TROPOPAUSE_INIT

IF (LHOOK) CALL DR_HOOK('BASCOE_CHEM_INI',1,ZHOOK_HANDLE )

CONTAINS



!       Check correct tracer indices
!       -----------------------------------------------------------
SUBROUTINE TRACER_IDX_CHECK_BASCOE(YGFL)


USE BASCOE_MODULE  , ONLY : &
 & IO3,  IH2O2,  ICH4, ICO,  IHNO3,  ICH3OOH,  ICH2O, INO, &
 & IHO2 ,ICH3 ,ICH3O ,IHCO ,ICH3O2 ,IOH ,INO2 ,IN2O5 , &
 & IHO2NO2 ,INO3 ,IN2O ,IH2O ,IOCLO ,IHCL ,ICLONO2 ,IHOCL , &
 & ICL2 ,IHBR ,IBRONO2,ICL2O2,IHOBR,IBRCL ,ICFC11 ,ICFC12 ,&
 & ICFC113 ,ICFC114 ,ICFC115 ,&
 & ICCL4 ,ICLNO2 ,ICH3CCL3 ,ICH3CL ,IHCFC22 ,ICH3BR ,IHF ,IHA1301 ,&
 & IHA1211 ,ICHBR3 ,ICLOO ,IO ,IO1D ,IN ,ICLO ,ICL ,&
 & IBR ,IBRO ,IH ,IH2 ,ICO2 ,IBR2, ICH2BR2, ISTRATAER
 
   
USE YOMLUN             , ONLY : NULOUT
USE PARKIND1           , ONLY : JPIM  , JPRB
USE YOM_YGFL           , ONLY : TYPE_GFLD
USE YOMHOOK            , ONLY  : LHOOK,   DR_HOOK
IMPLICIT NONE

! Local parameters

! * counters
TYPE(TYPE_GFLD),INTENT(INOUT):: YGFL
INTEGER(KIND=JPIM) :: JL
LOGICAL            :: LLFOUND
REAL(KIND=JPRB)                :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('TRACER_IDX_CHECK_BASCOE',0,ZHOOK_HANDLE )

ASSOCIATE(NCHEM=>YGFL%NCHEM, YCHEM=>YGFL%YCHEM)
   DO JL = 1,NCHEM  
      LLFOUND = .FALSE.
     SELECT CASE ( TRIM( YCHEM(JL)%CNAME ) ) 
       CASE ('O3')    ; LLFOUND = ( IO3 == JL )
       CASE ('H2O2')  ; LLFOUND = (IH2O2 == JL ) 
       CASE ('CH4')   ; LLFOUND = (ICH4 == JL )
       CASE ('CO')    ; LLFOUND = (ICO == JL )
       CASE ('HNO3')  ; LLFOUND = (IHNO3 == JL )
       CASE ('CH3OOH'); LLFOUND = (ICH3OOH == JL )
       CASE ('CH2O')  ; LLFOUND = (ICH2O == JL )
       CASE ('NO')    ; LLFOUND = (INO == JL )
       CASE ('HO2')   ; LLFOUND = (IHO2 == JL )
       CASE ('CH3')   ; LLFOUND = (ICH3 == JL )
       CASE ('CH3O')  ; LLFOUND = (ICH3O == JL )
       CASE ('HCO')   ; LLFOUND = (IHCO == JL )
       CASE ('CH3O2') ; LLFOUND = (ICH3O2 == JL )
       CASE ('OH')    ; LLFOUND = (IOH == JL )
       CASE ('NO2')   ; LLFOUND = (INO2 == JL )
       CASE ('N2O5')  ; LLFOUND = (IN2O5 == JL )
       CASE ('HO2NO2'); LLFOUND = (IHO2NO2 == JL )
       CASE ('NO3')   ; LLFOUND = (INO3 == JL )
       CASE ('N2O')   ; LLFOUND = (IN2O == JL )
       CASE ('H2O')   ; LLFOUND = (IH2O == JL )
       CASE ('OCLO')  ; LLFOUND = (IOCLO == JL )
       CASE ('HCL')   ; LLFOUND = (IHCL == JL )
       CASE ('CLONO2'); LLFOUND = (ICLONO2 == JL )
       CASE ('HOCL')  ; LLFOUND = (IHOCL == JL )
       CASE ('CL2')   ; LLFOUND = (ICL2 == JL )
       CASE ('HBR')   ; LLFOUND = (IHBR == JL )
       CASE ('BRONO2'); LLFOUND = (IBRONO2 == JL )
       CASE ('CL2O2') ; LLFOUND = (ICL2O2 == JL )
       CASE ('HOBR')  ; LLFOUND = (IHOBR == JL )
       CASE ('BRCL')  ; LLFOUND = (IBRCL == JL )
       CASE ('CFC11') ; LLFOUND = (ICFC11 == JL )
       CASE ('CFC12') ; LLFOUND = (ICFC12 == JL )
       CASE ('CFC113'); LLFOUND = (ICFC113 == JL )
       CASE ('CFC114'); LLFOUND = (ICFC114 == JL )
       CASE ('CFC115'); LLFOUND = (ICFC115 == JL )
       CASE ('CCL4')  ; LLFOUND = (ICCL4 == JL )
       CASE ('CLNO2') ; LLFOUND = (ICLNO2 == JL )
       CASE ('CH3CCL3'); LLFOUND = (ICH3CCL3 == JL )
       CASE ('CH3CL') ; LLFOUND = (ICH3CL == JL )
       CASE ('HCFC22'); LLFOUND = (IHCFC22 == JL )
       CASE ('CH3BR') ; LLFOUND = (ICH3BR == JL )
       CASE ('HF')    ; LLFOUND = (IHF == JL )
       CASE ('HA1301'); LLFOUND = (IHA1301 == JL )
       CASE ('HA1211'); LLFOUND = (IHA1211 == JL )
       CASE ('CHBR3') ; LLFOUND = (ICHBR3 == JL )
       CASE ('CLOO')  ; LLFOUND = (ICLOO == JL )
       CASE ('O')     ; LLFOUND = (IO == JL )
       CASE ('O1D')   ; LLFOUND = (IO1D == JL )
       CASE ('N')     ; LLFOUND = (IN == JL )
       CASE ('CLO')   ; LLFOUND = (ICLO == JL )
       CASE ('CL')    ; LLFOUND = (ICL == JL )
       CASE ('BR')    ; LLFOUND = (IBR == JL )
       CASE ('BRO')   ; LLFOUND = (IBRO == JL )
       CASE ('H')     ; LLFOUND = (IH == JL )
       CASE ('H2')    ; LLFOUND = (IH2 == JL )
       CASE ('CO2')   ; LLFOUND = (ICO2 == JL )
       CASE ('BR2')   ; LLFOUND = (IBR2 == JL )
       CASE ('CH2BR2'); LLFOUND = (ICH2BR2 == JL )
       CASE ('NOXA')  ; LLFOUND = .TRUE. 
       CASE ('STRATAER')   ; LLFOUND = (ISTRATAER == JL )
       CASE DEFAULT
         WRITE(NULOUT,*) 'ERROR BASCOE_chem_ini: no matching tracer name for '//TRIM(YCHEM(JL)%CNAME)
         CALL ABOR1('BASCOE_chem_ini: No matching tracer name available')
     END SELECT
 
     IF (.NOT. LLFOUND ) THEN 
       WRITE(NULOUT,*) 'ERROR BASCOE_chem_ini: Wrong tracer index or status for  '//TRIM(YCHEM(JL)%CNAME)
       CALL ABOR1('BASCOE_chem_ini: wrong tracer index tracer name')
     ENDIF   
  ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRACER_IDX_CHECK_BASCOE',1,ZHOOK_HANDLE )

 END SUBROUTINE TRACER_IDX_CHECK_BASCOE

!       Read file with infor for BASCOE photolysis calculations
!       -----------------------------------------------------------
SUBROUTINE BASCOE_J_TABLES_READ
USE BASCOE_MODULE      , ONLY :  NZEN,NDISS,NJO3,NJLEV, ZJLEV_TABLES, &
           & SZA_TABLES, O3COL_TABLES, ALJ_TABLES, JNAMES
USE YOMLUN             , ONLY : NULOUT
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            ,ONLY  : LHOOK,   DR_HOOK

IMPLICIT NONE

!-----------------------------------------------------------------------
!  Local variables
!-----------------------------------------------------------------------
REAL(KIND=JPRB)                :: ZHOOK_HANDLE
INTEGER(KIND=JPIM), PARAMETER  :: IUTMP=77
LOGICAL, PARAMETER             :: LLDEBUG = .TRUE.
INTEGER(KIND=JPIM)             :: IJLEV, IJO3, IDISS, IZEN, IOS, INDX
REAL(KIND=JPRB)                :: ZNEWVAL, ZXYJO3(NJO3), ZNEW_SZA(NZEN), ZTMP
CHARACTER(LEN=128)             :: CL_FILENM


#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('BASCOE_J_TABLES_READ',0,ZHOOK_HANDLE )


!-----------------------------------------------------------------------
!  Read the O3 overhad columns corresponding to the ozone standard profiles
!-----------------------------------------------------------------------


      WRITE(*,*) 'J_TABLES_READ: reading the J tables'
      ! if (lj_tmls) THEN
      !   CL_FILENM = '../data_in/j_tables/t_mls/info_j.dat'
      ! else
      !   CL_FILENM = '../data_in/j_tables/t_msis/info_j.dat'
      ! ENDIF
      CL_FILENM = 'info_j.dat'
      OPEN( IUTMP, FILE=TRIM(ADJUSTL(CL_FILENM)), FORM='FORMATTED',ACTION='READ',STATUS='OLD', IOSTAT=IOS )
      IF( IOS /= 0 ) THEN
         WRITE(NULOUT,*)'J_TABLES_READ: Error opening >'//TRIM(ADJUSTL(CL_FILENM))//'< , ios=',IOS
         CALL ABOR1("J_TABLES_READ: Error opening a J-data input file")
      ENDIF
      CALL CSKIP( '!', IUTMP )
      READ(IUTMP,'(42x,i6)') INDX
      IF( INDX/=NJO3 ) THEN
        WRITE(NULOUT,*)'J_TABLES_READ fatal error: njo3 & file mismatch'
        WRITE(NULOUT,*)'njo3, i',NJO3, INDX
        CALL ABOR1("ERROR in J_TABLES_READ")
      ENDIF
      READ(IUTMP,'(42x,i6)') INDX
      IF(INDX/=NJLEV) THEN
        CALL ABOR1("J_TABLES_READ fatal error: njlev & file mismatch")
      ENDIF
      READ(IUTMP,'(42x,i6)') INDX
      IF( INDX/=NZEN ) THEN
        CALL ABOR1("J_TABLES_READ fatal error: nzen & file mismatch")
      ENDIF
      CALL CSKIP( '!', IUTMP )
      DO IJLEV = 1, NJLEV
         READ(IUTMP,*) ZJLEV_TABLES(IJLEV) &
     &                    , ( O3COL_TABLES(IJLEV,IJO3), IJO3 = 1, NJO3 )
      ENDDO
      CLOSE( IUTMP )

!-----------------------------------------------------------------------
!  Read the J tables
!-----------------------------------------------------------------------
      SZA_TABLES(:) = -999._JPRB
      ZXYJO3(:) = -999._JPRB
      DO IDISS = 1, NDISS
         !filenm = STRF_TOLOW( jnames(idiss) )   ! jname
         !filenm = '../data_in/j_tables/sb14a_svn6720/j_' // TRIM(ADJUSTL(filenm)) //'.dat'
         !CL_FILENM = STRF_TOLOW( jnames(idiss) )   ! jname - to lower-case . This doesn't work easily
         CL_FILENM = JNAMES(IDISS)                  ! jname - w/o capitals !!!
         CL_FILENM = 'j_' // TRIM(ADJUSTL(CL_FILENM)) //'.dat'
!         write(NULOUT,*)'J_TABLES_READ fname:',CL_FILENM
         OPEN( IUTMP, FILE=TRIM(ADJUSTL(CL_FILENM)),  FORM='FORMATTED',ACTION='READ',STATUS = 'OLD', IOSTAT = IOS )
         IF( IOS /= 0 ) THEN
           WRITE(NULOUT,*)'J_TABLES_READ: Error opening >'//TRIM(ADJUSTL(CL_FILENM))//'< , ios=',IOS
           CALL ABOR1("J_TABLES_READ: Error opening a J-data input file")
         ENDIF
         CALL CSKIP( '!', IUTMP )
         DO IJO3 = 1, NJO3
            CALL CSKIP( '!', IUTMP )
            READ(IUTMP,'(42x,E5.2)') ZNEWVAL
            IF( ZXYJO3(IJO3) == -999._JPRB ) THEN
               ZXYJO3(IJO3) = ZNEWVAL
             ELSEIF( ZNEWVAL /= ZXYJO3(IJO3) .OR. &
     &                ZNEWVAL /= O3COL_TABLES(1,IJO3) ) THEN
               CALL ABOR1("J_TABLES_READ error: ZXYJO3 (surf O3col) mismatch")
            ENDIF
            CALL CSKIP( '!', IUTMP )
            READ(IUTMP,'(32x,99(10x,e6.1))') ( ZNEW_SZA(IZEN), IZEN=1,NZEN )
            IF( ALL( SZA_TABLES(:) == -999._JPRB ) ) THEN
               SZA_TABLES(:) = ZNEW_SZA(:)
             ELSEIF( ANY( ZNEW_SZA /=  SZA_TABLES) ) THEN
               CALL ABOR1("J_TABLES_READ error: sza (zenith angles) mismatch")
            ENDIF
            CALL CSKIP( '!', IUTMP )
            DO IJLEV = 1, NJLEV
               READ(IUTMP,'(2F16.1,22(E16.5))') ZNEWVAL, ZTMP, &
     &                   ( ALJ_TABLES(IZEN,IJLEV,IJO3,IDISS), IZEN=1, NZEN )
               IF( ZNEWVAL /= ZJLEV_TABLES(IJLEV) ) THEN
                 CALL ABOR1("J_TABLES_READ error: zjlev (vert level) mismatch")
               ENDIF
            ENDDO
         ENDDO
         CLOSE( IUTMP )
         WRITE(NULOUT,*)'>'//TRIM(ADJUSTL(CL_FILENM))//'< read'
      ENDDO
      WRITE(NULOUT,*) 'J_TABLES_READ: read successfully ',NDISS,' J tables'

!-----------------------------------------------------------------------
!  Store the (natural) LOG of the J tables - set alj_global to default
!-----------------------------------------------------------------------
      ALJ_TABLES = MAX( 1.D-30, ALJ_TABLES )
      ALJ_TABLES = LOG( ALJ_TABLES )

!-----------------------------------------------------------------------
! Diagnostics and error reporting
!-----------------------------------------------------------------------
      IF( LLDEBUG ) THEN
         DO IZEN = 1, NZEN
            WRITE(NULOUT,'(a,i3,a,f9.3)') 'J_TABLES_READ: izen= ',IZEN &
     &          ,' ; sza_tables= ',SZA_TABLES(IZEN)
         ENDDO
         WRITE(NULOUT,*) '   alj_tables(jlev=31=30km,idiss=1=O2,' &
     &       ,'izen=5=60deg,ijo3=2=260DU)= ',ALJ_TABLES(5,31,2,1)
      ENDIF

IF (LHOOK) CALL DR_HOOK('BASCOE_J_TABLES_READ',1,ZHOOK_HANDLE )

END SUBROUTINE BASCOE_J_TABLES_READ



SUBROUTINE CSKIP( CD , KUNIT )
!--------------------------------------------------------------------
!   ... Skip lines starting with char c in opened file iunit
!--------------------------------------------------------------------
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE PARKIND1           , ONLY : JPIM,  JPRB

      IMPLICIT NONE
!-----------------------------------------------------------------------
!  Local variables
!-----------------------------------------------------------------------
REAL(KIND=JPRB)                :: ZHOOK_HANDLE
CHARACTER(LEN=*), INTENT(IN)   :: CD
INTEGER(KIND=JPIM), INTENT(IN) :: KUNIT
CHARACTER(LEN=5)               :: CL_C
LOGICAL                        :: LLOK
INTEGER(KIND=JPIM)             :: ILEN

IF (LHOOK) CALL DR_HOOK('CSKIP',0,ZHOOK_HANDLE )

LLOK = .FALSE.
ILEN = LEN_TRIM(CD)
DO WHILE (.NOT. LLOK)
   READ(KUNIT,'(a)')CL_C
!   print*, CL_C
   IF (CL_C(:ILEN)/=CD)  LLOK = .TRUE.
ENDDO
BACKSPACE(KUNIT)

IF (LHOOK) CALL DR_HOOK('CSKIP',1,ZHOOK_HANDLE )
END SUBROUTINE CSKIP






SUBROUTINE BASCOE_SETBIN
USE BASCOE_MODULE      , ONLY :  NBINS, RMIN, RMAX, PTSIZE, D1
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK
USE YOMCST             , ONLY : RPI

!     Subroutine SETBIN must be called once before any call to
!     subroutines PSCBOX, or INITSP.
!
!     This subroutine calculates the radius, surface area, and volume of
!     each particle size bin on a geometrically increasing volume scale.
!     Further the lower and upper volume bin borders are calculated, and
!     the bin radius-width in æm.
!     These values are stored in array PTSIZE to be used througout the
!     PSC box model, and posssibly also in the calling program unit. The
!     values in PTSIZE must not be changed by the calling program unit.
!     The content of array PTSIZE is as follows:
!         Radius (m):                            PTSIZE(I,1)
!         Particle surface area (m**2):          PTSIZE(I,2)
!         Particle volume (m**3):                PTSIZE(I,3)
!         Lower bin border (m**3):               PTSIZE(I,4)
!         Upper bin border (m**3):               PTSIZE(I,5)
!         Bin radius-width (microns):            PTSIZE(I,6)
!         ln(r):                                 PTSIZE(I,7)
!         (ln(r))**2:                            PTSIZE(I,8)
!     In array RADIUSCLASS is stored limiting radii in cululated size distributions.
!
!
!
!     Input:
!     INTEGER NBINS
!     REAL(KIND=8)  RMIN,RMAX
!
!     Output:
!     REAL PTSIZE(NBINS,8)
!
!     Input:
!         NBINS:                  Number of radii groups
!         RMIN:    (microns)      Minimum particle radius
!         RMAX:    (microns)      Minimum particle radius  in initial state
!
!     Output:
!         PTSIZE:  (m,m**2,m**3)  Particle radii, surface, volume, etc.

IMPLICIT NONE
!-----------------------------------------------------------------------
!  Local variables
!-----------------------------------------------------------------------
REAL(KIND=JPRB)                :: ZVRATIO
INTEGER(KIND=JPIM)             :: JK
REAL(KIND=JPRB)                :: ZHOOK_HANDLE
!----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BASCOE_SETBIN',0,ZHOOK_HANDLE )

ZVRATIO=EXP(LOG(RMAX/RMIN)/(REAL(NBINS-1)/3.0))
D1=((2.0/(ZVRATIO+1.0))**(1.0/3.0))*(ZVRATIO**(1.0/3.0)-1.0)
!VH LOGVR=LOG(ZVRATIO)
DO JK=1,NBINS
!         Radius (m):
          PTSIZE(JK,1)=RMIN*1.0E-6*ZVRATIO**((JK-1.0)/3.0)
!         Particle surface area (m**2):
          PTSIZE(JK,2)=4.0*RPI*PTSIZE(JK,1)**2
!         Particle volume (m**3):
          PTSIZE(JK,3)=4.0*RPI*(PTSIZE(JK,1)**3)/3.0
!         Lower bin border (m**3):
          PTSIZE(JK,4)=PTSIZE(JK,3)*2.0/(ZVRATIO+1.0)
!         Upper bin border (m**3):
          PTSIZE(JK,5)=PTSIZE(JK,4)*ZVRATIO
!         Bin radius-width (microns):
          PTSIZE(JK,6)=PTSIZE(JK,1)*D1*1.0E6
!         ln(r):
          PTSIZE(JK,7)=LOG(PTSIZE(JK,1))
!         (ln(r))**2:
          PTSIZE(JK,8)=PTSIZE(JK,7)**2
ENDDO
!----------------------------------------------------------------------------
!      VR=VRATIO
!      ZERO=NDMIN
      D1=D1/SQRT(2.0*RPI)
!      SEDI=.TRUE.
!----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BASCOE_SETBIN',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOE_SETBIN




SUBROUTINE BASCOE_TROPOPAUSE_INIT
!-----------------------------------------------------------------------
! Calculate jtropop, the pressure index of tropopause
!                                                simonc, v2s35, Jul 2003
! VH - Here setup the fall-back option 
!-----------------------------------------------------------------------
USE BASCOE_MODULE      , ONLY : PTROP_SOC_B,NLAT_PTROPO, LATS_PTROPO
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK


IMPLICIT NONE
!-----------------------------------------------------------------------
!  Local variables
!-----------------------------------------------------------------------

! SOCRATES tropopause vertical index in SOCRATES grid
INTEGER(KIND=JPIM),PARAMETER   :: JNLAT_SOC=35
INTEGER(KIND=JPIM),DIMENSION(35),PARAMETER :: IZM=(/ &
!VH     &    2*9, 2*10, 2*11, 12, 13, 14, 15, 2*16, 11*17, 2*16, &
!VH     &           15, 14, 13, 12, 2*11, 2*10, 2*9 /)
     &    9,9, 10,10, 11,11, 12, 13, 14, 15, 16,16, &
     &   17,17,17,17,17,17,17,17,17,17,17, 16,16, &
     &           15, 14, 13, 12, 11,11, 10,10, 9,9 /)
REAL(KIND=JPRB), DIMENSION(35) :: ZLAT_SOC, ZPTROP_SOC
REAL(KIND=JPRB), PARAMETER     :: ZPSURF_STD = 101325. ! std p at surf (Pa)

INTEGER(KIND=JPIM)             :: JLAT
REAL(KIND=JPRB)                :: ZHOOK_HANDLE
LOGICAL                        :: LL_OK
!----------------------------------------------------------------------------
#include "abor1.intfb.h"
!----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BASCOE_TROPOPAUSE_INIT',0,ZHOOK_HANDLE )


 ! interpolate to 1-deg resolution
 LATS_PTROPO(1:NLAT_PTROPO) = (/ ( ( 180._JPRB/NLAT_PTROPO ) * REAL(JLAT) - 90._JPRB, JLAT=1, NLAT_PTROPO) /)

 ! SOCRATES Climatology
 ZLAT_SOC(1:JNLAT_SOC)  = (/ ( 5. * REAL(JLAT) - 90., JLAT=1, JNLAT_SOC) /)
 ZPTROP_SOC(1:JNLAT_SOC) = ZPSURF_STD * EXP( - REAL(IZM(1:JNLAT_SOC)-1) / 7. )
 CALL BASCOE_INTERP8( NLAT_PTROPO, LATS_PTROPO, PTROP_SOC_B, JNLAT_SOC, ZLAT_SOC, ZPTROP_SOC, &
     &                LL_OK, 'asbndry')
 IF( .NOT. LL_OK ) THEN
    CALL ABOR1("BASCOE_TROPOPAUSE_INIT: INTERP of ZPTROP_SOC failed")
 ENDIF

IF (LHOOK) CALL DR_HOOK('BASCOE_TROPOPAUSE_INIT',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOE_TROPOPAUSE_INIT




SUBROUTINE BASCOE_SAGE_INIT
USE BASCOE_MODULE      , ONLY :  IALT_SAGE,ILAT_SAGE,Y2AREA_LAT,LAT_SAGE, AREA_LAT, &
        & E_SAGE,ZTROP_SAGE, ALT_SAGE
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK


IMPLICIT NONE
!-----------------------------------------------------------------------
!  Local variables
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM)             :: JK,JL
REAL(KIND=JPRB)                :: ZLATWORK(ILAT_SAGE)
REAL(KIND=JPRB)                :: ZHOOK_HANDLE
!----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BASCOE_SAGE_INIT',0,ZHOOK_HANDLE )



DO JK=1,IALT_SAGE
  DO JL=1,ILAT_SAGE
      !!  S(Z,ZT,E0)=((0.8*(Z-ZT)/20.0)+0.7)*E0*1.0E-6
      AREA_LAT(JL,JK)=((0.8_JPRB*(ALT_SAGE(JK)-ZTROP_SAGE(JL))/20.0_JPRB)+0.7_JPRB)* &
                     & E_SAGE(JL,JK)*1.0E-6_JPRB
  ENDDO
  CALL BASCOE_SPLINE1(LAT_SAGE,AREA_LAT(1,JK),ILAT_SAGE, &
     &        ZLATWORK,Y2AREA_LAT(1,JK))
ENDDO



IF (LHOOK) CALL DR_HOOK('BASCOE_SAGE_INIT',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOE_SAGE_INIT


SUBROUTINE BASCOE_SPLINE1(PX,PY,KN,PWORK,PY2)
!     Routine to calculate 2.nd derivatives of tabulated function
!     Y(i)=Y(Xi), to be used for cubic spline calculation.

USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK


IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KN
REAL(KIND=JPRB), INTENT(IN)    :: PX(KN),PY(KN)
REAL(KIND=JPRB), INTENT(OUT)   :: PWORK(KN),PY2(KN)
!-----------------------------------------------------------------------
!  Local variables
!-----------------------------------------------------------------------
!VH INTEGER(KIND=JPIM)             :: KLO,KHI
INTEGER(KIND=JPIM)             :: JI
REAL(KIND=JPRB)                :: ZSIG,ZP,ZQN,ZUN,ZYP1,ZYPN
REAL(KIND=JPRB)                :: ZHOOK_HANDLE
!----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BASCOE_SPLINE1',0,ZHOOK_HANDLE )
!
      ZYP1=(PY(2)-PY(1))/(PX(2)-PX(1))
      ZYPN=(PY(KN)-PY(KN-1))/(PX(KN)-PX(KN-1))
      IF(ZYP1 > 99.0E+30_JPRB) THEN
          PY2(1)=0.0
          PWORK(1)=0.0
      ELSE
          PY2(1)=-0.5E0
          PWORK(1)=(3.0E0/(PX(2)-PX(1)))*((PY(2)-PY(1))/(PX(2)-PX(1))-ZYP1)
      ENDIF
      DO JI=2,KN-1
          ZSIG=(PX(JI)-PX(JI-1))/(PX(JI+1)-PX(JI-1))
          ZP=ZSIG*PY2(JI-1)+2.0E0
          PY2(JI)=(ZSIG-1.0E0)/ZP
          PWORK(JI)=(6.0E0*((PY(JI+1)-PY(JI))/(PX(JI+1)-PX(JI))-(PY(JI)-PY(JI-1)) &
     &             /(PX(JI)-PX(JI-1)))/(PX(JI+1)-PX(JI-1))-ZSIG*PWORK(JI-1))/ZP
      ENDDO
      IF(ZYPN > 99.0E+30_JPRB) THEN
          ZQN=0.0
          ZUN=0.0
      ELSE
          ZQN=0.5E0_JPRB
          ZUN=(3.0E0_JPRB/(PX(KN)-PX(KN-1)))*(ZYPN-(PY(KN)-PY(KN-1))/(PX(KN)-PX(KN-1)))
      ENDIF
      PY2(KN)=(ZUN-ZQN*PWORK(KN-1))/(ZQN*PY2(KN-1)+1.0E0_JPRB)
      DO JI=KN-1,1,-1
          PY2(JI)=PY2(JI)*PY2(JI+1)+PWORK(JI)
      ENDDO
!

IF (LHOOK) CALL DR_HOOK('BASCOE_SPLINE1',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOE_SPLINE1


SUBROUTINE BASCOE_INTERP8( KN_OUT, PX_OUT, PY_OUT, KN, PX_IN, PY_IN, &
!VH     &                   LD_OK,  CD_EXT_VALS, LD_SPLINE, LD_ON_LOG)
     &                   LD_OK,  CD_EXT_VALS)

USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK
USE YOMLUN             , ONLY : NULERR

IMPLICIT NONE

!-----------------------------------------------------------------------
!   ... Dummy args
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM), INTENT(IN) :: KN_OUT, KN
REAL(KIND=JPRB), INTENT(IN)    :: PX_IN(KN), PY_IN(KN), PX_OUT(KN_OUT)
REAL(KIND=JPRB), INTENT(INOUT) :: PY_OUT(KN_OUT)
!VH LOGICAL, optional, INTENT(in)  :: LD_SPLINE, LD_ON_LOG
CHARACTER(LEN=7), INTENT(IN)   :: CD_EXT_VALS
LOGICAL,           INTENT(OUT) :: LD_OK

!-----------------------------------------------------------------------
!   ... Local variables
!-----------------------------------------------------------------------
LOGICAL :: LL_LOG_INTERP, LL_INTERP_SPLINE
INTEGER(KIND=JPIM) :: JI, ILO, IHI, JK, JKLO, JKHI
REAL(KIND=JPRB) :: ZP, ZSIG, ZA, ZB, ZH
REAL(KIND=JPRB), DIMENSION(KN)     :: ZX, ZY, ZY2, ZU
REAL(KIND=JPRB), DIMENSION(KN_OUT) :: ZX_OUT1
CHARACTER(LEN=7) :: CL_EXT
REAL(KIND=JPRB)                :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',0,ZHOOK_HANDLE )

      LD_OK = .FALSE.
      LL_LOG_INTERP = .FALSE.
!VH      if( PRESENT( LD_ON_LOG ) ) LL_LOG_INTERP = LD_ON_LOG
      LL_INTERP_SPLINE = .FALSE.
!VH      if( PRESENT( LD_SPLINE ) ) LL_INTERP_SPLINE = LD_SPLINE
      CL_EXT = 'allzero'
      !VH if( PRESENT( CD_EXT_VALS ) ) CL_EXT = CD_EXT_VALS
      CL_EXT = CD_EXT_VALS
      IF( CL_EXT/='notouch' .AND. CL_EXT/='allzero' .AND. CL_EXT/='asbndry' .AND. &
     &    CL_EXT/='extrapo' ) THEN
         WRITE(NULERR,*) 'INTERP: Error: "CD_EXT_VALS" keyword not understood'
         IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',1,ZHOOK_HANDLE )
         RETURN
      ENDIF


!-----------------------------------------------------------------------
!  Make sure vectors conform to increasing x.
!-----------------------------------------------------------------------
      IF( PX_IN(2) < PX_IN(1) ) THEN
         ZX(KN:1:-1) = PX_IN(1:KN)
         ZY(KN:1:-1) = PY_IN(1:KN)
       ELSE
         ZX = PX_IN
         ZY = PY_IN
      ENDIF
      ZX_OUT1 = PX_OUT
      IF( KN_OUT > 1 ) THEN
         IF( PX_OUT(2) < PX_OUT(1) ) ZX_OUT1(KN_OUT:1:-1) = PX_OUT(1:KN_OUT)
      ENDIF

!-----------------------------------------------------------------------
!  Take log of values IF necessary
!-----------------------------------------------------------------------
      IF( LL_LOG_INTERP ) THEN
         IF ( ANY( ZY(1:KN) <= 0. ) ) THEN
            WRITE(NULERR,*) ' INTERP: Error: some input data is neg/null,'
            WRITE(NULERR,*) '   but log interpolation was specified.'
           IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',1,ZHOOK_HANDLE )
           RETURN
         ENDIF
         ZY(1:KN) = LOG( ZY(1:KN) )
      ENDIF

!-----------------------------------------------------------------------
!  test if data is sorted
!-----------------------------------------------------------------------
      IF( ANY( ZX(2:KN) < ZX(1:KN-1) ) ) THEN
         WRITE(NULERR,*)' INTERP: Error: input grid not sorted'
         IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',1,ZHOOK_HANDLE )
         RETURN
      ENDIF
      IF( ANY( ZX_OUT1(2:KN_OUT) <= ZX_OUT1(1:KN_OUT-1) ) ) THEN
         WRITE(NULERR,*)' INTERP: Error: target grid not sorted'
         IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',1,ZHOOK_HANDLE )
         RETURN
      ENDIF
      IF( (ZX_OUT1(1) >= ZX(KN)) .OR. (ZX_OUT1(KN_OUT) <= ZX(1)) ) THEN
          WRITE(NULERR,*)' INTERP: Error: target grid outside of input grid'
          IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',1,ZHOOK_HANDLE )
        RETURN
      ENDIF

      IF( LL_INTERP_SPLINE ) THEN
!-----------------------------------------------------------------------
!  Calculate ZY2, the 2d derivative of interpolating function at input ZX
!-----------------------------------------------------------------------
         ZY2(1) = 0._JPRB
         ZY2(KN) = 0._JPRB
         ZU(1) = 0._JPRB
         DO JI= 2, KN-1
            ZSIG = ( ZX(JI) - ZX(JI-1) ) / ( ZX(JI+1) - ZX(JI-1) )
            ZP = ZSIG * ZY2(JI-1) + 2._JPRB
            ZY2(JI) = ( ZSIG - 1. ) / ZP
            ZU(JI) = ( 6. * ( (ZY(JI+1)-ZY(JI)) / (ZX(JI+1)-ZX(JI)) &
     &                    - (ZY(JI)-ZY(JI-1)) / (ZX(JI)-ZX(JI-1)) ) &
     &                  / (ZX(JI+1)-ZX(JI-1)) - ZSIG * ZU(JI-1) ) &
     &           / ZP
         ENDDO
         DO JI = KN-1, 1, -1
           ZY2(JI) = ZY2(JI)*ZY2(JI+1) + ZU(JI)
         ENDDO
      ENDIF

!-----------------------------------------------------------------------
!  Find interval (ilo,ihi) where the target grid is inside the input grid
!-----------------------------------------------------------------------
      DO ILO = 1, KN_OUT
         IF( ZX_OUT1(ILO) >= ZX(1) ) EXIT
      ENDDO
      DO IHI = KN_OUT, 1, -1
         IF( ZX_OUT1(IHI) < ZX(KN) ) EXIT
      ENDDO

!-----------------------------------------------------------------------
!  Interpolate linearily or on cubic spline between ilo and ihi
!-----------------------------------------------------------------------
      JKLO = 1
      JKHI = 2
      DO JI = ILO, IHI
         IF( (ZX(JKLO) > ZX_OUT1(JI)) .OR. (ZX(JKHI) <= ZX_OUT1(JI)) ) THEN
            DO JK = JKLO, KN-1
               IF( (ZX(JK) <= ZX_OUT1(JI)) .AND. (ZX(JK+1) > ZX_OUT1(JI)) ) &
     &            EXIT
            ENDDO
            JKLO = JK
            JKHI = JK + 1
         ENDIF
         ZH = ZX(JKHI) - ZX(JKLO)
         ZA = ( ZX(JKHI) - ZX_OUT1(JI) ) / ZH
         ZB = ( ZX_OUT1(JI) - ZX(JKLO) ) / ZH
         PY_OUT(JI) = ZA*ZY(JKLO) + ZB*ZY(JKHI)
         IF( LL_INTERP_SPLINE ) PY_OUT(JI) = PY_OUT(JI) &
     &            + ( (ZA*ZA*ZA-ZA)*ZY2(JKLO) + (ZB*ZB*ZB-ZB)*ZY2(JKHI) )*ZH*ZH / 6.
      ENDDO

!-----------------------------------------------------------------------
!  if ext == 'extrapo', extrapolate linearly below and/or above x(n)
!-----------------------------------------------------------------------
      IF( CL_EXT == 'extrapo' .AND. (IHI < KN_OUT) ) THEN
         ZA = (ZY(KN) - ZY(KN-1)) / (ZX(KN) - ZX(KN-1))
         PY_OUT(IHI+1:KN_OUT) = PY_OUT(IHI) &
     &               + ZA * (ZX_OUT1(IHI+1:KN_OUT) - ZX_OUT1(IHI))
         IF( .NOT. LL_LOG_INTERP ) THEN
            IF( PY_OUT(IHI) > 0. ) THEN
               PY_OUT(IHI+1:KN_OUT) = MAX( PY_OUT(IHI+1:KN_OUT), 0._JPRB )
             ELSE
               PY_OUT(IHI+1:KN_OUT) = MIN( PY_OUT(IHI+1:KN_OUT), 0._JPRB )
            ENDIF
         ENDIF
      ENDIF
      IF( CL_EXT == 'extrapo' .AND. (ILO > 1) ) THEN
         ZA = (ZY(2) - ZY(1)) / (ZX(2) - ZX(1))
         PY_OUT(1:ILO-1) = PY_OUT(ILO) &
     &               + ZA * (ZX_OUT1(1:ILO-1) - ZX_OUT1(ILO))
         IF( .NOT. LL_LOG_INTERP ) THEN
            IF( PY_OUT(ILO) > 0. ) THEN
               PY_OUT(1:ILO-1) = MAX( PY_OUT(1:ILO-1), 0._JPRB )
             ELSE
               PY_OUT(1:ILO-1) = MIN( PY_OUT(1:ILO-1), 0._JPRB )
            ENDIF
         ENDIF
      ENDIF

!-----------------------------------------------------------------------
!  Get back to original order, make a last test
!-----------------------------------------------------------------------
      IF( LL_LOG_INTERP ) THEN
         IF( CL_EXT == 'extrapo' ) THEN
            PY_OUT(1:KN_OUT) = EXP( PY_OUT(1:KN_OUT) )
          ELSE
            PY_OUT(ILO:IHI) = EXP( PY_OUT(ILO:IHI) )
         ENDIF
      ENDIF
      IF( CL_EXT == 'allzero' ) THEN
         IF( ILO > 1 ) PY_OUT(1:ILO-1) = 0.
         IF( IHI < KN_OUT ) PY_OUT(IHI+1:KN_OUT) = 0.
       ELSEIF( CL_EXT == 'asbndry' ) THEN
         IF( ILO > 1 ) PY_OUT(1:ILO-1) = PY_OUT(ILO)
         IF( IHI < KN_OUT ) PY_OUT(IHI+1:KN_OUT) = PY_OUT(IHI)
      ENDIF
      IF( KN_OUT > 1 ) THEN
         IF( PX_OUT(2) < PX_OUT(1) ) PY_OUT(1:KN_OUT) = PY_OUT(KN_OUT:1:-1)
      ENDIF
      IF( PX_OUT(KN_OUT) == PX_IN(KN) ) PY_OUT(KN_OUT) = PY_IN(KN)
      IF( ALL( PY_IN > 0. ) .AND. ANY( PY_OUT < 0. ) ) THEN
         WRITE(*,*)' INTERP: Error: all input > 0., some output < 0.'
         IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',1,ZHOOK_HANDLE )
         RETURN
      ENDIF

      LD_OK = .TRUE.

IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOE_INTERP8


END SUBROUTINE BASCOE_CHEM_INI 
