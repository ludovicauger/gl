MODULE BATOR_POOL_BALANCE_MOD

!**************************************************************************************************
! Source Filename  | bator_pool_balance_mod.F90
! Author           | LF Meunier (CNRM/GMAP/OBS)
! Creation Date    | 23/04/2015
!--------------------------------------------------------------------------------------------------
! Description : Assign portions of bator observation arrays to ODB pools
!
!   Notations: **iobs** will refer to the position of the observation in the
!              bator ZENT array
!              **iobs_loc** will refer to the position of the observation in a 
!              given ODB pool
!              **kpool** is the number of a given ODB pool
!              **inbpool** is the total number of ODB pools (defined in
!              bator_module)
!
! The aim of this module is to provide functions to link a given iobs to a
! (iobs_loc,kpool) pair.
!
! Two strategies are availlable :
!   1. ISIMPLE_BALANCING:
!     The ZENT array is divided in inbpool continuous portions, each portion is
!     assigned to a given ODB pool
!   2. IPACKET_BALANCING:
!     The ZENT array is sliced in small packet (of size NPacketSize). Packets
!     are assigned to ODB pools in a round-robin way.
!
! The optimal strategy is selected during the module initialisation given the
! number of timeslots, the number of pools and the total number of observations
!
!==================================================================================================
! Public interfaces:
!
! pool_balance_init
! pool_balance_free
! pool_balance_nobs
! pool_balance_nwagons_bat
! pool_balance_nwagons_odb
! pool_balance_iobs_npool
! pool_balance_iobs_loc2global
! pool_balance_iwag_loc2global_off
! 
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************

USE PARKIND1, ONLY            : JPIM, JPRB, JPRD
USE YOMHOOK, ONLY             : LHOOK, DR_HOOK
USE YOMCOCTP, ONLY            : NSATOB, NSATEM, NSCATT
USE BATOR_MODULE, ONLY        : batout, inbobs, inbpool, inbslot, zent, zentsup, ncinlv, &
                              & FORCE_MTD_POOL_BALANCE, PACKETSIZE_POOL_BALANCE, NCIOTP
USE RANDOM_NUMBERS_MIX, ONLY  : INITIALIZE_RANDOM_NUMBERS, UNIFORM_DISTRIBUTION, &
                              & RANDOMNUMBERSTREAM

IMPLICIT NONE

INTEGER(JPIM), PARAMETER  :: ISIMPLE_BALANCING = 1
INTEGER(JPIM), PARAMETER  :: IPACKET_BALANCING = 2

INTEGER(JPIM) :: NPacketSize  ! Packet size for IPACKET_BALANCING strategy

! Module variables (private)
LOGICAL       :: l_mod_initialised = .FALSE.
INTEGER(JPIM) :: i_balancing_method
INTEGER(JPIM) :: i_tmp_break_pidx, i_tmp_break_offset, i_offset
INTEGER(JPIM), ALLOCATABLE :: i_nobs_pool(:)
INTEGER(JPIM), ALLOCATABLE :: i_nobs_pool_cum(:)
INTEGER(JPIM), ALLOCATABLE :: i_nwagon_pool_bat(:), i_nwagon_pool_odb(:)
INTEGER(JPIM), ALLOCATABLE :: i_index_wagon(:)

PRIVATE

PUBLIC :: pool_balance_init, pool_balance_free, &
        & pool_balance_nobs, pool_balance_nwagons_bat, pool_balance_nwagons_odb, &
        & pool_balance_iobs_npool, &
        & pool_balance_iobs_loc2global, pool_balance_iwag_loc2global_off

INTERFACE pool_balance_nobs
MODULE PROCEDURE pool_balance_nobs_sca, pool_balance_nobs_1D
END INTERFACE

INTERFACE pool_balance_iobs_loc2global
MODULE PROCEDURE pool_balance_iobs_loc2global_sca, pool_balance_iobs_loc2global_1D
END INTERFACE

INTERFACE pool_balance_iwag_loc2global_off
MODULE PROCEDURE pool_balance_iwag_loc2global_off_sca, &
               & pool_balance_iwag_loc2global_off_1D
END INTERFACE

CONTAINS

!=====================================================================

#define pshift(jpool) (MOD(jpool + i_offset - 1, inbpool) + 1)
#define punshift(jpool) (MODULO(jpool - i_offset - 1, inbpool) + 1)

FUNCTION pool_balance_offset()
!**************************************************************************************************
! Subroutine/Function | pool_balance_offset
! Source Filename     | bator_pool_balance_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 23/04/2015
!--------------------------------------------------------------------------------------------------
! Description : Return a random offset
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  INTEGER(KIND=JPIM)        :: pool_balance_offset

  INTEGER(KIND=JPIM)        :: ISEED
  REAL(KIND=JPRB)           :: ZRAND(1), zhook_handle
  TYPE(RANDOMNUMBERSTREAM)  :: YDSTREAM
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_offset',0,zhook_handle)

  IF (inbobs > 0) THEN
    ISEED=INT(ZENT(1,NCIOTP))
    ! If sensible, use the sensor number
    IF (ANY(ISEED==(/NSCATT,NSATEM/))) THEN
      ISEED = ISEED + 100 * INT(ZENTSUP(1,1)) + 100 * INT(ZENTSUP(inbobs,1))
    ENDIF
    IF (ISEED==NSATOB) THEN
      ISEED = ISEED + 100 * INT(ZENTSUP(1,5)) + 100 * INT(ZENTSUP(inbobs,5))
    ENDIF
    ISEED=ISEED + 1000
    CALL INITIALIZE_RANDOM_NUMBERS(ISEED,YDSTREAM)
    CALL UNIFORM_DISTRIBUTION(ZRAND,YDSTREAM)
    pool_balance_offset = INT(ZRAND(1) * inbpool)
  ELSE
    pool_balance_offset = 0
  ENDIF
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_offset',1,zhook_handle)

END FUNCTION pool_balance_offset

SUBROUTINE pool_balance_init(zdataloc1)
!**************************************************************************************************
! Subroutine/Function | pool_balance_init
! Source Filename     | bator_pool_balance_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 23/04/2015
!--------------------------------------------------------------------------------------------------
! Description : Initialise the pool balancing module
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  REAL(KIND=JPRD), INTENT(IN) :: zdataloc1(INBOBS)
  INTEGER(KIND=JPIM)  :: jpool, jpool_shift, infull_packets, ilast_packet_size, jobs, iglob
  REAL(KIND=JPRB)     :: zhook_handle
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_init',0,zhook_handle)

  ALLOCATE(i_nobs_pool(inbpool))
  ALLOCATE(i_nwagon_pool_bat(inbpool))
  ALLOCATE(i_nwagon_pool_odb(inbpool))
  ALLOCATE(i_index_wagon(inbobs))

  ! Use packet balancing only if there are several timeslots and if the
  ! number of observations is big enough
  NPacketSize = PACKETSIZE_POOL_BALANCE
  IF (FORCE_MTD_POOL_BALANCE > 0) THEN
    i_balancing_method = FORCE_MTD_POOL_BALANCE
  ELSE
    IF ((INBSLOT > 1) .AND. (INBPOOL > 1) .AND. ((NPacketSize * INBPOOL) < INBOBS)) THEN
      i_balancing_method = IPACKET_BALANCING
    ELSE
      i_balancing_method = ISIMPLE_BALANCING
    ENDIF
  ENDIF

  ! Initialisations
  IF (i_balancing_method == IPACKET_BALANCING) THEN
    i_offset = pool_balance_offset() 
  ENDIF

  ! Calculate the number of observations per pool
  IF (i_balancing_method == IPACKET_BALANCING) THEN
    infull_packets = INBOBS / NPacketSize
    ilast_packet_size = MOD(INBOBS, infull_packets)
    DO jpool = 1, inbpool
      jpool_shift = pshift(jpool)
      ! Deal with of full packets
      i_nobs_pool(jpool_shift) = NPacketSize * (infull_packets / INBPOOL)
      IF (jpool <= MOD(infull_packets, inbpool)) THEN
        i_nobs_pool(jpool_shift) =  i_nobs_pool(jpool_shift) + NPacketSize
      ENDIF
      ! Deal with the last packet
      IF (jpool == MOD(infull_packets, inbpool) + 1) THEN
        i_nobs_pool(jpool_shift) =  i_nobs_pool(jpool_shift) + ilast_packet_size
      ENDIF
    ENDDO

  ! Calculate the number of observations per pool
  ELSE ! ISIMPLE_BALANCING
    i_nobs_pool(1:) = (INBOBS / INBPOOL)
    i_tmp_break_pidx = MOD(INBOBS,INBPOOL) + 1
    DO jpool = 1, i_tmp_break_pidx - 1
      i_nobs_pool(jpool) = i_nobs_pool(jpool) + 1
    ENDDO
    IF (i_tmp_break_pidx > 1) THEN
      i_tmp_break_offset = SUM(i_nobs_pool(1:i_tmp_break_pidx-1))
    ELSE
      i_tmp_break_offset = 0
    ENDIF
    ! Accumulated number of observations
    ALLOCATE(i_nobs_pool_cum(0:inbpool))
    i_nobs_pool_cum(0) = 0
    DO jpool = 1, inbpool
      i_nobs_pool_cum(jpool) = i_nobs_pool_cum(jpool-1) + i_nobs_pool(jpool)
    ENDDO
  ENDIF

  ! Index WAGONs
  IF (inbobs > 0) THEN
    i_index_wagon(1) = 0
    DO jobs=2, inbobs
      i_index_wagon(jobs) = i_index_wagon(jobs-1) + INT(zent(jobs-1,ncinlv))
    ENDDO
  ENDIF

  l_mod_initialised = .true.

  ! Count WAGONs both for Bator arrays and ODB arrays
  IF (inbpool > 1) THEN
    DO jpool=1, inbpool
      i_nwagon_pool_bat(jpool) = 0
      i_nwagon_pool_odb(jpool) = 0
      DO jobs=1, i_nobs_pool(jpool)
        iglob = pool_balance_iobs_loc2global(jpool,jobs)
        i_nwagon_pool_bat(jpool) = i_nwagon_pool_bat(jpool) + &
                                 & INT(zent(iglob, ncinlv))
        i_nwagon_pool_odb(jpool) = i_nwagon_pool_odb(jpool) + &
                                 & INT(zdataloc1(iglob))
      ENDDO
    ENDDO
  ELSE
    i_nwagon_pool_bat(1) = i_index_wagon(inbobs) + INT(zent(inbobs, ncinlv))
    i_nwagon_pool_odb(1) = SUM(zdataloc1(1:inbobs))
  ENDIF
 
  CALL pool_balance_printinfo

  IF (LHOOK) CALL DR_HOOK('pool_balance_init',1,zhook_handle)
END SUBROUTINE pool_balance_init

#define CHECK_INITIALISED IF (.NOT. l_mod_initialised) \
  CALL ABOR1("bator_pool_balance_mod module was not intialised")

SUBROUTINE pool_balance_free
!**************************************************************************************************
! Subroutine/Function | pool_balance_free
! Source Filename     | bator_pool_balance_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 23/04/2015
!--------------------------------------------------------------------------------------------------
! Description : Deallocate module variables (the module won't be initialised anymore)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  REAL(KIND=JPRB)     :: zhook_handle
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_free',0,zhook_handle)
  CHECK_INITIALISED

  IF (ALLOCATED(i_nobs_pool)) DEALLOCATE(i_nobs_pool)
  IF (ALLOCATED(i_nobs_pool_cum)) DEALLOCATE(i_nobs_pool_cum)
  IF (ALLOCATED(i_nwagon_pool_bat)) DEALLOCATE(i_nwagon_pool_bat)
  IF (ALLOCATED(i_nwagon_pool_odb)) DEALLOCATE(i_nwagon_pool_odb)
  IF (ALLOCATED(i_index_wagon)) DEALLOCATE(i_index_wagon)
  l_mod_initialised = .false.

  IF (LHOOK) CALL DR_HOOK('pool_balance_free',1,zhook_handle)
END SUBROUTINE

SUBROUTINE pool_balance_printinfo
#define WRITE_AUTO_A WRITE(batout, '("bator_pool_balance_mod: ",A)')
#define WRITE_AUTO_AI WRITE(batout, '("bator_pool_balance_mod: ",A,I10)')
!**************************************************************************************************
! Subroutine/Function | pool_balance_printinfo
! Source Filename     | bator_pool_balance_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 23/04/2015
!--------------------------------------------------------------------------------------------------
! Description : Utility routine that output configuration data
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  REAL(KIND=JPRB)     :: zhook_handle
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_printinfo',0,zhook_handle)

  IF (l_mod_initialised) THEN
    IF (i_balancing_method == IPACKET_BALANCING) THEN
      WRITE_AUTO_A "IPACKET_BALANCING method will be used"
      WRITE_AUTO_AI "Packet size is:     ", NPacketSize
      WRITE_AUTO_AI "Random pool offset: ", i_offset
    ELSE ! ISIMPLE_BALANCING
      WRITE_AUTO_A "ISIMPLE_BALANCING method will be used"
    ENDIF
    WRITE_AUTO_AI "Total number of observations:          ", sum(i_nobs_pool)
    WRITE_AUTO_AI "Total number of wagon in bator arrays: ", sum(i_nwagon_pool_bat)
    WRITE_AUTO_AI "Total number of wagon in ODB arrays:   ", sum(i_nwagon_pool_odb)
    WRITE_AUTO_A "Number of observations per pool:"
    WRITE(batout, *) i_nobs_pool
  ELSE
    WRITE_AUTO_A "Not initialised"
  ENDIF

  IF (LHOOK) CALL DR_HOOK('pool_balance_printinfo',1,zhook_handle)
#undef WRITE_AUTO_A
#undef WRITE_AUTO_AI
END SUBROUTINE pool_balance_printinfo

!=====================================================================

FUNCTION pool_balance_nobs_sca(kpool)
!**************************************************************************************************
! Subroutine/Function | pool_balance_nobs_sca
! Source Filename     | bator_pool_balance_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 23/04/2015
!--------------------------------------------------------------------------------------------------
! Description : Return the number of observations for a given pool
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  INTEGER(KIND=JPIM), INTENT(IN)  :: kpool
  INTEGER(KIND=JPIM)  :: pool_balance_nobs_sca
  REAL(KIND=JPRB)     :: zhook_handle
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_nobs',0,zhook_handle)
  CHECK_INITIALISED
  pool_balance_nobs_sca = i_nobs_pool(kpool)

  IF (LHOOK) CALL DR_HOOK('pool_balance_nobs',1,zhook_handle)
END FUNCTION pool_balance_nobs_sca

FUNCTION pool_balance_nobs_1D()
!**************************************************************************************************
! Subroutine/Function | pool_balance_nobs_1D
! Source Filename     | bator_pool_balance_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 23/04/2015
!--------------------------------------------------------------------------------------------------
! Description : Return an array with the number of observations in each pool
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  INTEGER(KIND=JPIM)  :: pool_balance_nobs_1D(inbpool)
  REAL(KIND=JPRB)     :: zhook_handle
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_nobs_1D',0,zhook_handle)
  CHECK_INITIALISED
  pool_balance_nobs_1D = i_nobs_pool

  IF (LHOOK) CALL DR_HOOK('pool_balance_nobs_1D',1,zhook_handle)
END FUNCTION pool_balance_nobs_1D

!=====================================================================

FUNCTION pool_balance_nwagons_bat(kpool)
!**************************************************************************************************
! Subroutine/Function | pool_balance_nwagons_bat
! Source Filename     | bator_pool_balance_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 23/04/2015
!--------------------------------------------------------------------------------------------------
! Description : Return the number of wagons in bator arrays for a given pool
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  INTEGER(KIND=JPIM), INTENT(IN)  :: kpool
  INTEGER(KIND=JPIM)  :: pool_balance_nwagons_bat
  REAL(KIND=JPRB)     :: zhook_handle
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_nwagons_bat',0,zhook_handle)
  CHECK_INITIALISED

  pool_balance_nwagons_bat = i_nwagon_pool_bat(kpool)

  IF (LHOOK) CALL DR_HOOK('pool_balance_nwagons_bat',1,zhook_handle)
END FUNCTION pool_balance_nwagons_bat

FUNCTION pool_balance_nwagons_odb(kpool)
!**************************************************************************************************
! Subroutine/Function | pool_balance_nwagons_odb
! Source Filename     | bator_pool_balance_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 23/04/2015
!--------------------------------------------------------------------------------------------------
! Description : Return the number of wagons in ODB arrays for a given pool
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  INTEGER(KIND=JPIM), INTENT(IN)  :: kpool
  INTEGER(KIND=JPIM)  :: pool_balance_nwagons_odb
  REAL(KIND=JPRB)     :: zhook_handle
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_nwagons_odb',0,zhook_handle)
  CHECK_INITIALISED

  pool_balance_nwagons_odb = i_nwagon_pool_odb(kpool)
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_nwagons_odb',1,zhook_handle)
END FUNCTION pool_balance_nwagons_odb

!=====================================================================

#define PACKET_BAL_REVERSE(iobs,kpool) (\
(((iobs-1) / NPacketSize) * inbpool + \
 (punshift(kpool)-1)) * NPacketSize + \
MOD(iobs-1, NPacketSize) + 1)

FUNCTION pool_balance_iobs_loc2global_sca(kpool, kobs)
!**************************************************************************************************
! Subroutine/Function | pool_balance_iobs_loc2global_sca
! Source Filename     | bator_pool_balance_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 23/04/2015
!--------------------------------------------------------------------------------------------------
! Description : Given a pool number (kpool) and the observation position (kobs) in this pool, 
!               returns the position of the observation in global arrays (i.e. ZENT)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  INTEGER(KIND=JPIM), INTENT(IN)  :: kpool, kobs
  INTEGER(KIND=JPIM)  :: pool_balance_iobs_loc2global_sca
  REAL(KIND=JPRB)     :: zhook_handle
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_iobs_loc2global_sca',0,zhook_handle)
  CHECK_INITIALISED

  IF (i_balancing_method == IPACKET_BALANCING) THEN
    pool_balance_iobs_loc2global_sca = PACKET_BAL_REVERSE(kobs,kpool)
  ELSE ! ISIMPLE_BALANCING
    pool_balance_iobs_loc2global_sca = i_nobs_pool_cum(kpool - 1) + kobs
  ENDIF
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_iobs_loc2global_sca',1,zhook_handle)
END FUNCTION pool_balance_iobs_loc2global_sca

FUNCTION pool_balance_iobs_loc2global_1D(kpool)
!**************************************************************************************************
! Subroutine/Function | pool_balance_iobs_loc2global_1D
! Source Filename     | bator_pool_balance_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 23/04/2015
!--------------------------------------------------------------------------------------------------
! Description : Given a pool number (kpool), returns an array that maps observations to their 
!               position in global arrays (i.e. ZENT)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  INTEGER(KIND=JPIM), INTENT(IN)  :: kpool
  INTEGER(KIND=JPIM)  :: pool_balance_iobs_loc2global_1D(i_nobs_pool(kpool))
  INTEGER(KIND=JPIM)  :: jobs
  REAL(KIND=JPRB)     :: zhook_handle
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_iobs_loc2global_1D',0,zhook_handle)
  CHECK_INITIALISED

  IF (i_balancing_method == IPACKET_BALANCING) THEN
    DO jobs=1, i_nobs_pool(kpool)
      pool_balance_iobs_loc2global_1D(jobs) = PACKET_BAL_REVERSE(jobs,kpool)
    ENDDO
  ELSE ! ISIMPLE_BALANCING
    DO jobs=1, i_nobs_pool(kpool)
      pool_balance_iobs_loc2global_1D(jobs) = i_nobs_pool_cum(kpool - 1) + jobs
    ENDDO
  ENDIF
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_iobs_loc2global_1D',1,zhook_handle)
END FUNCTION pool_balance_iobs_loc2global_1D

#undef PACKET_BAL_REVERSE

!=====================================================================

FUNCTION pool_balance_iwag_loc2global_off_sca(kpool, kobs)
!**************************************************************************************************
! Subroutine/Function | pool_balance_iwag_loc2global_off_sca
! Source Filename     | bator_pool_balance_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 23/04/2015
!--------------------------------------------------------------------------------------------------
! Description : Given a pool number (kpool) and the observation position (kobs) in this pool, 
!               returns the offset of the observation wagon in global arrays (i.e. ZWAGON)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  INTEGER(KIND=JPIM), INTENT(IN)  :: kpool, kobs
  INTEGER(KIND=JPIM)  :: pool_balance_iwag_loc2global_off_sca
  REAL(KIND=JPRB)     :: zhook_handle
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_iwag_loc2global_off_sca',0,zhook_handle)
  CHECK_INITIALISED

  pool_balance_iwag_loc2global_off_sca = &
  & i_index_wagon(pool_balance_iobs_loc2global_sca(kpool, kobs))
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_iwag_loc2global_off_sca',1,zhook_handle)
END FUNCTION pool_balance_iwag_loc2global_off_sca

FUNCTION pool_balance_iwag_loc2global_off_1D(kpool)
!**************************************************************************************************
! Subroutine/Function | pool_balance_iwag_loc2global_off_1D
! Source Filename     | bator_pool_balance_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 23/04/2015
!--------------------------------------------------------------------------------------------------
! Description : Given a pool number (kpool), returns an array that maps observations wagons to 
!               their offset in global arrays (i.e. ZWAGON)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  INTEGER(KIND=JPIM), INTENT(IN)  :: kpool
  INTEGER(KIND=JPIM)  :: pool_balance_iwag_loc2global_off_1D(i_nobs_pool(kpool))
  INTEGER(KIND=JPIM)  :: jobs, iobs_global(i_nobs_pool(kpool))
  REAL(KIND=JPRB)     :: zhook_handle
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_iwag_loc2global_off_1D',0,zhook_handle)
  CHECK_INITIALISED

  iobs_global = pool_balance_iobs_loc2global_1D(kpool)
  DO jobs = 1, i_nobs_pool(kpool)
    pool_balance_iwag_loc2global_off_1D(jobs) = i_index_wagon(iobs_global(jobs))
  ENDDO
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_iwag_loc2global_off_1D',1,zhook_handle)
END FUNCTION pool_balance_iwag_loc2global_off_1D

!=====================================================================

FUNCTION pool_balance_iobs_npool(kobs)
!**************************************************************************************************
! Subroutine/Function | pool_balance_iobs_npool
! Source Filename     | bator_pool_balance_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 23/04/2015
!--------------------------------------------------------------------------------------------------
! Description : Given the location of an observation in global arrays (i.e. ZENT), returns
!               the number of the pool it has been affected to.
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  INTEGER(KIND=JPIM), INTENT(IN)  :: kobs
  INTEGER(KIND=JPIM)  :: pool_balance_iobs_npool
  REAL(KIND=JPRB)     :: zhook_handle
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_iobs_npool',0,zhook_handle)
  CHECK_INITIALISED

  IF (i_balancing_method == IPACKET_BALANCING) THEN
    pool_balance_iobs_npool = pshift(MOD(((kobs - 1) / NPacketSize), inbpool) + 1)
  ELSE ! ISIMPLE_BALANCING
    IF (kobs <= i_tmp_break_offset) THEN
      pool_balance_iobs_npool = (kobs - 1) / i_nobs_pool(1) + 1
    ELSE
      pool_balance_iobs_npool = (kobs - i_tmp_break_offset - 1) / &
                              & i_nobs_pool(i_tmp_break_pidx) + &
                              & i_tmp_break_pidx
    ENDIF
  ENDIF
  
  IF (LHOOK) CALL DR_HOOK('pool_balance_iobs_npool',1,zhook_handle)
END FUNCTION pool_balance_iobs_npool

#undef CHECK_INITIALISED
#undef pshift
#undef punshift

END MODULE BATOR_POOL_BALANCE_MOD
