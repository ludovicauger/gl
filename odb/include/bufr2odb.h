INTERFACE
subroutine bufr2odb_pgps(h,current_seqno,kerr)
USE PARKIND1  ,ONLY : JPIM 
USE ODBI

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: current_seqno
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_pgps

subroutine bufr2odb_snow(h,current_seqno,kerr)

USE PARKIND1  ,ONLY : JPIM
USE ODBI

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: current_seqno
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_snow

subroutine bufr2odb_temp(h,current_seqno,kerr)
USE PARKIND1  ,ONLY : JPIM
USE ODBI

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: current_seqno
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_temp

subroutine bufr2odb_ims(h,current_seqno,thinning, kerr)

USE PARKIND1  ,ONLY : JPIM
USE ODBI

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: current_seqno
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_ims

subroutine bufr2odb_synop(h,current_seqno,kerr)

USE PARKIND1  ,ONLY : JPIM
USE ODBI

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: current_seqno
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_synop

subroutine bufr2odb_aircraft(h,current_seqno,kerr)
USE PARKIND1  ,ONLY : JPIM
USE ODBI

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: current_seqno
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_aircraft

subroutine bufr2odb_metar(h,current_seqno,kerr)
USE PARKIND1  ,ONLY : JPIM
USE ODBI

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: current_seqno
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_metar

subroutine bufr2odb_windprofiler(h,current_seqno,kerr)
USE PARKIND1  ,ONLY : JPIM
USE ODBI

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: current_seqno
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_windprofiler

subroutine bufr2odb_205(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_205

subroutine bufr2odb_aeolus(h,message_number,kmodlev,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM), intent(inout)    :: h
INTEGER(KIND=JPIM), intent(inout)    :: message_number
INTEGER(KIND=JPIM), intent(inout)    :: kerr
INTEGER(KIND=JPIM), intent(in)       :: kmodlev

end subroutine bufr2odb_aeolus

subroutine bufr2odb_airs(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_airs

subroutine bufr2odb_amsre_1d(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_amsre_1d

subroutine bufr2odb_amsr2_1d(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_amsr2_1d

subroutine bufr2odb_ascat(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_ascat

subroutine bufr2odb_atms(h,message_number,thinning,kerr,lallsky)
USE PARKIND1  ,ONLY : JPIM

implicit none


INTEGER(KIND=JPIM)              , intent(inout)    :: h
INTEGER(KIND=JPIM)              , intent(inout)    :: message_number
INTEGER(KIND=JPIM)              , intent(inout)    :: thinning
INTEGER(KIND=JPIM)              , intent(inout)    :: kerr
LOGICAL                         , intent(in)       :: lallsky

end subroutine bufr2odb_atms

subroutine bufr2odb_atovs(h,message_number,thinning,kerr,lallsky)
USE PARKIND1  ,ONLY : JPIM

implicit none


INTEGER(KIND=JPIM)              , intent(inout)    :: h
INTEGER(KIND=JPIM)              , intent(inout)    :: message_number
INTEGER(KIND=JPIM)              , intent(inout)    :: thinning
INTEGER(KIND=JPIM)              , intent(inout)    :: kerr
LOGICAL                         , intent(in)       :: lallsky

end subroutine bufr2odb_atovs

subroutine bufr2odb_fy3(h,message_number,thinning,kerr,lallsky,instr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
LOGICAL                         , intent(in)       :: lallsky
CHARACTER(LEN=256)              , intent(in)      :: instr

end subroutine bufr2odb_fy3

subroutine bufr2odb_gch1(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_gch1

subroutine bufr2odb_gch2(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_gch2

subroutine bufr2odb_gch3(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_gch3

subroutine bufr2odb_gch4(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_gch4

subroutine bufr2odb_gch5(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_gch5

subroutine bufr2odb_gbrad(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_gbrad

subroutine bufr2odb_raingg(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_raingg

subroutine bufr2odb_iasi(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_iasi

subroutine bufr2odb_iscat(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_iscat

subroutine bufr2odb_meris(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_meris

subroutine bufr2odb_modisaer(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_modisaer

subroutine bufr2odb_msg(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_msg

subroutine bufr2odb_mwri_1d(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_mwri_1d

subroutine bufr2odb_oscat(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_oscat

subroutine bufr2odb_paob(h,message_number,kerr)
USE PARKIND1  ,ONLY : JPIM

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_paob

subroutine bufr2odb_qscat(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_qscat

subroutine bufr2odb_radio(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_radio

subroutine bufr2odb_radio_lat_lon(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_radio_lat_lon

subroutine bufr2odb_rain_rates(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_rain_rates

subroutine bufr2odb_rain_gauges(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_rain_gauges

subroutine bufr2odb_reo3(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_reo3

subroutine bufr2odb_satob(h,message_number,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_satob

subroutine bufr2odb_scat(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_scat

subroutine bufr2odb_smos(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_smos

subroutine bufr2odb_ssmi(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr

end subroutine bufr2odb_ssmi

subroutine bufr2odb_ssmis_1d(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_ssmis_1d

subroutine bufr2odb_tmi(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_tmi

subroutine bufr2odb_windsat(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM

implicit none

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
end subroutine bufr2odb_windsat

END INTERFACE
