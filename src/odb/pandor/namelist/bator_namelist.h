!-------------------------------------------------------------------
! bator_namelist.h 
!
!  D. Puech   CNRM/GMAP/AAD    12/1999
!-------------------------------------------------------------------
! Modifications
!   21/01/2000 : Puech D. : regroupement nadirs et nanbob
!   10/04/2007 : Trojakova A. : adding NLON_GRIB,NLAT_GRIB
!   11/12/2008 : Payan C. : adding LAMVMAP_SATBYCH
!   03/08/2009 : Guillaume F. : adding TS_AMSUA,TS_AMSUB,TS_HIRS,TS_IASI,TS_SSMI,TS_SSMIS
!   11/09/2009 : Payan C. : adding NAMVLST_SATID,NAMVMAP_BUFRTYPBYPROD
!   18/09/2009 : Guillaume F. : adding TS_AIRS
!   05/10/2009 : Guillaume F. : adding TS_GEOWIND and deleting LAMVMAP_SATBYCH,
!                               NAMVLST_SATID,NAMVMAP_BUFRTYPBYPROD
!   18/12/2009 : Payan C. : adding nscawsolmax_dcdascat
!   09/07/2010 : F. Guillaume : adding INbTypeObs
!-------------------------------------------------------------------

   NAMELIST / NADIRS / LLPRINT, NBSAUT, ECTERO, NFREQ_SEV, &
                     & LMKCMARPL, NLON_GRIB, NLAT_GRIB, ASCAT_RESOL,&
                     & SIGMAO_COEF, NSAMPL_RADAR, &
                     & INbTypeObs, &
                     & TS_SSMIS, TS_IASI, TS_SSMI, TS_AMSUA, TS_AMSUB, &
                     & TS_HIRS, TS_AIRS, TS_GEOWIND,nscawsolmax_dcdascat,&
                     & LMFBUFR

