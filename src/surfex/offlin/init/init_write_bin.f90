MODULE MODI_INIT_WRITE_BIN

INTERFACE 

!######################
SUBROUTINE INIT_WRITE_BIN(HREC,KPATCH,OWFL)
!######################
!
IMPLICIT NONE
CHARACTER(LEN=16),        INTENT(IN)     :: HREC    
INTEGER,                  INTENT(IN)     :: KPATCH    
LOGICAL,                  INTENT(INOUT)  :: OWFL

END SUBROUTINE INIT_WRITE_BIN

   END INTERFACE

END MODULE MODI_INIT_WRITE_BIN

!---------------------------------------------------
!---------------------------------------------------
!---------------------------------------------------
!---------------------------------------------------
!     ######################
      SUBROUTINE INIT_WRITE_BIN(HREC,KPATCH,OWFL)
!     ######################
!
!!****  *INIT_WRITE_BIN_n* Initialize array name to be written and associated
!!                         unit number
!!
!!    PURPOSE
!!    -------
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	A. LEMONSU     *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!
!
!*       0.   DECLARATIONS
!             ------------
!
!
USE MODD_IO_SURF_BIN,ONLY:NMASK, NFULL, CMASK
USE MODD_WRITE_BIN,  ONLY:NUNIT0, NVAR, CVAR, JPVAR, NIND
USE MODD_SELECT,     ONLY:CNAME_USER, LSELECT_USER
USE MODD_SURF_ATM_n, ONLY:NDIM_FULL
USE MODD_ISBA_n,     ONLY:NPATCH
!
IMPLICIT NONE
!
CHARACTER(LEN=16),   INTENT(IN)     :: HREC    
INTEGER,             INTENT(IN)     :: KPATCH    
LOGICAL,             INTENT(INOUT)  :: OWFL
INTEGER                             :: IPVAR, IP, IVAR, IFIELD, JFIELD, IRECL
INTEGER                             :: IRECLEN
LOGICAL                             :: LMATCH
!
!------------------------------------------------------------------------------
IPVAR=JPVAR
!
IF ( COUNT(CVAR(:)=='                ') == IPVAR ) THEN
   IVAR=NUNIT0
ELSE
   IVAR=MAXVAL(NVAR(:))
ENDIF
!
IF (.NOT.LSELECT_USER) THEN
!
   IF ( COUNT(HREC==CVAR(:)) == 0                    .AND.  &
        (HREC(1:2)/='D_'                           ) .AND.  &
        (HREC(1:2)/='DX'                           ) .AND.  &
        (HREC(1:2)/='DY'                           ) .AND.  &
        (HREC(1:4)/='CLAY'                         ) .AND.  &
        (HREC(1:4)/='SAND'                         ) .AND.  &
        (HREC(1:2)/='ZS'                           ) .AND.  &
        (HREC(1:4)/='SSO_'                         ) .AND.  &
        (HREC(1:4)/='Q2M_'                         ) .AND.  &
        (HREC(1:4)/='RESA'                         ) .AND.  &
        (HREC(1:3)/='RI_'                          ) .AND.  &
        (HREC(1:5)/='REG_L'                        ) .AND.  &
        (HREC(1:3)/='AOS'                          ) .AND.  &
        (HREC(1:3)/='HO2'                          ) .AND.  &
        (HREC(1:3)/='RGL'                          ) .AND.  &
        (HREC(1:3)/='SWD'                          ) .AND.  &
        (HREC(1:3)/='SWU'                          ) .AND.  &
        (HREC(1:3)/='LWD'                          ) .AND.  &
        (HREC(1:3)/='LWU'                          ) .AND.  &
        (HREC(1:3)/='ALB'                          ) .AND.  &
        (HREC(1:2)/='DG'                           ) .AND.  &
        (HREC(1:2)/='CV'                           ) .AND.  &
        (HREC(1:5)/='GAMMA'                        ) .AND.  &
        (HREC(1:5)/='RSMIN'                        ) .AND.  &
        (HREC(1:5)/='WRMAX'                        ) .AND.  &
        (HREC(1:5)/='Z0REL'                        ) .AND.  &
        (HREC(1:5)/='Z0SEA'                        ) .AND.  &
        (HREC(1:7)/='Z0WATER'                      ) .AND.  &
        (HREC(4:6)/='_ZS'                          ) .AND.  &
        (HREC(1:7)/='VEGTYPE'                      ) .AND.  &
        (HREC(1:5)/='COVER'                        ) .AND.  &
        (HREC(1:5)/='IRRIG'                        ) .AND.  &
        (HREC(1:4)/='TI_R'                         ) .AND.  &
        (HREC(1:3)/='CD_'                          ) .AND.  &
        (HREC(1:3)/='CE_'                          ) .AND.  &
        (HREC(1:3)/='CH_'                          ) .AND.  &
        (HREC(1:4)/='FMU_'                         ) .AND.  &
        (HREC(1:4)/='FMV_'                         ) .AND.  &
        (HREC(1:5)/='DRAIN'                        ) .AND.  &
        (HREC(1:4)/='EVAP'                         ) .AND.  &
        (HREC(1:6)/='GFLUXC'                       ) .AND.  &
        (HREC(1:6)/='GFLUX_'                       ) .AND.  &
        (HREC(1:6)/='HORTON'                       ) .AND.  &
        (HREC(1:6)/='RUNOFF'                       ) .AND.  &
        (HREC(1:6)/='SNMELT'                       ) .AND.  &
        (HREC(1:6)/='DRIVEG'                       ) .AND.  &
        (HREC(1:2)/='Z0'                           )        ) THEN

        IVAR = IVAR+1
        CVAR(IVAR-NUNIT0) = HREC
        NVAR(IVAR-NUNIT0) = IVAR
<<<<<<< .working
        IRECL=NDIM_FULL*KPATCH*4
        OPEN(UNIT=IVAR,FILE=TRIM(HREC)//'.BIN',FORM='UNFORMATTED',ACCESS='DIRECT',RECL=IRECL)
=======
        IRECLEN=NDIM_FULL*KPATCH*4
        OPEN(UNIT=IVAR,FILE=TRIM(HREC)//'.BIN',FORM='UNFORMATTED',ACCESS='DIRECT',RECL=IRECLEN)
>>>>>>> .merge-right.r7673
        OWFL=.TRUE.
   
   ELSEIF ( COUNT(HREC==CVAR(:)) /= 0 ) THEN
   
         DO IP=1, IPVAR
            IF (HREC==CVAR(IP)) THEN
               IVAR=NVAR(IP)
            ENDIF
         ENDDO

         OWFL=.TRUE.
   ELSE
      OWFL=.FALSE.
   ENDIF
!
ELSE
!        
   IFIELD=COUNT(CNAME_USER /= '            ')
  
   LMATCH=.FALSE.
   DO JFIELD=1,IFIELD
      IF ( TRIM(CNAME_USER(JFIELD))==TRIM(HREC) )  THEN
           LMATCH=.TRUE.
      ENDIF
   ENDDO

   IF ( COUNT(HREC==CVAR(:)) == 0 .AND. LMATCH ) THEN

      IVAR = IVAR+1
      CVAR(IVAR-NUNIT0) = HREC
      NVAR(IVAR-NUNIT0) = IVAR
<<<<<<< .working
      IRECL=NDIM_FULL*KPATCH*8
      OPEN(UNIT=IVAR,FILE=TRIM(HREC)//'.BIN',FORM='UNFORMATTED',ACCESS='DIRECT',RECL=IRECL)
=======
      IRECLEN=NDIM_FULL*KPATCH*8
      OPEN(UNIT=IVAR,FILE=TRIM(HREC)//'.BIN',FORM='UNFORMATTED',ACCESS='DIRECT',RECL=IRECLEN)
>>>>>>> .merge-right.r7673
      OWFL=.TRUE.

   ELSEIF ( COUNT(HREC==CVAR(:)) /= 0 .AND. LMATCH) THEN

      DO IP=1, IPVAR
         IF (HREC==CVAR(IP)) THEN
            IVAR=NVAR(IP)
         ENDIF
      ENDDO

      OWFL=.TRUE.

   ELSE
      OWFL=.FALSE.
   ENDIF

ENDIF

NIND=IVAR
!
!------------------------------------------------------------------------------
!
END SUBROUTINE INIT_WRITE_BIN

