INTERFACE
SUBROUTINE RDCMEMIFS(klevs, kproma ,&
 & cmem_var ,&
 & phys_sm_fw ,&
 & phys_st_fw ,&
 & phys_skt_fw ,&
 & phys_t2m_fw ,&
 & phys_tlk_fw ,&
 & phys_sndt_fw ,&
 & phys_sndp_fw ,&
 & phys_laih_fw ,&
 & phys_lail_fw ,&
 & phys_fch_fw ,&
 & phys_fcl_fw ,&
 & phys_vegth_fw ,&
 & phys_vegtl_fw ,&
 & phys_or_fw ,&
 & phys_lsm_fw ,&
 & phys_stp_fw ,&
 & phys_ang_fw) 
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMLUN, ONLY : NULOUT
USE YOMCMEMTYPES
USE YOMCMEMPAR, ONLY : CIDVEG, CITVEG, CIATM,  LGPRINT,CNAMEID, LOFIELDEXP, nobs_atm,PPG, &
                    & LOMASK_OCEAN, LOMASK_AUTO, CFINOUT
 INTEGER(KIND=JPIM), INTENT(IN) :: klevs, kproma
 TYPE(CMEM_FIELDS) , INTENT(INOUT) :: cmem_var
 REAL (KIND=JPRB), INTENT(IN), DIMENSION (kproma,klevs) :: phys_sm_fw, phys_st_fw
 REAL (KIND=JPRB), INTENT(IN), DIMENSION (kproma) :: phys_skt_fw, phys_t2m_fw, phys_tlk_fw,&
 & phys_sndt_fw, phys_sndp_fw, phys_laih_fw, phys_lail_fw, phys_fch_fw,&
 & phys_fcl_fw, phys_or_fw, phys_lsm_fw, phys_ang_fw 
 INTEGER(KIND=JPIM), INTENT(IN), DIMENSION (kproma) :: phys_vegth_fw, phys_vegtl_fw, phys_stp_fw
END SUBROUTINE RDCMEMIFS
END INTERFACE
