subroutine map_reportype(groupid, platform, bufrtype,subtype,obstype,codetype,local_sensor,reportype,sensor)
use parkind1, only : JPIM, JPRB
implicit none
integer(kind=JPIM),intent(out)   :: groupid
integer(kind=JPIM), intent(in)   :: local_sensor, platform
integer(kind=JPIM), intent(in)   :: bufrtype, subtype, obstype, codetype
integer(kind=JPIM), intent(out)  :: reportype, sensor

!*AFwrite(0,*) 'map_reportype: bufrtype= ', bufrtype,' subtype= ',subtype,' obstype = ', obstype,' codetype = ', codetype, &
!*AF           ' platform = ',platform, 'local_sensor = ', local_sensor

if ((local_sensor == 0) .and. (platform == 708) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 1
  sensor = 605
end if
if ((local_sensor == 0) .and. (platform == 706) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 2
  sensor = 605
end if
if ((local_sensor == 0) .and. (platform == 707) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 3
  sensor = 605
end if
if ((local_sensor == 0) .and. (platform == 200) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 4
  sensor = 605
end if
if ((local_sensor == 0) .and. (platform == 201) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 5
  sensor = 605
end if
if ((local_sensor == 0) .and. (platform == 202) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 6
  sensor = 605
end if
if ((local_sensor == 0) .and. (platform == 203) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 7
  sensor = 605
end if
if ((local_sensor == 0) .and. (platform == 204) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 8
  sensor = 605
end if
if ((local_sensor == 0) .and. (platform == 205) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 9
  sensor = 605
end if
if ((local_sensor == 0) .and. (platform == 206) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 10
  sensor = 605
end if
if ((local_sensor == 0) .and. (platform == 207) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 11
  sensor = 605
end if
if ((local_sensor == 0) .and. (platform == 208) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 12
  sensor = 605
end if
if ((local_sensor == 0) .and. (platform == 209) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 13
  sensor = 605
end if
if ((local_sensor == 0) .and. (platform == 223) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 14
  sensor = 605
end if
if ((local_sensor == 0) .and. (platform == 4) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 15
  sensor = 605
end if
if ((local_sensor == 3) .and. (platform == 206) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1001
  sensor = 570
end if
if ((local_sensor == 3) .and. (platform == 207) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1002
  sensor = 570
end if
if ((local_sensor == 3) .and. (platform == 208) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1003
  sensor = 570
end if
if ((local_sensor == 3) .and. (platform == 209) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1004
  sensor = 570
end if
if ((local_sensor == 3) .and. (platform == 223) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1005
  sensor = 570
end if
if ((local_sensor == 3) .and. (platform == 222) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1006
  sensor = 570
end if
if ((local_sensor == 3) .and. (platform == 4) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1007
  sensor = 570
end if
if ((local_sensor == 3) .and. (platform == 784) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1008
  sensor = 570
end if
if ((local_sensor == 4) .and. (platform == 206) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 3
  reportype = 2001
  sensor = 574
end if
if ((local_sensor == 4) .and. (platform == 207) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 3
  reportype = 2002
  sensor = 574
end if
if ((local_sensor == 4) .and. (platform == 208) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 3
  reportype = 2003
  sensor = 574
end if
if ((local_sensor == 4) .and. (platform == 209) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 3
  reportype = 2004
  sensor = 574
end if
if ((local_sensor == 15) .and. (platform == 209) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 3
  reportype = 2005
  sensor = 203
end if
if ((local_sensor == 15) .and. (platform == 223) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 4
  reportype = 3001
  sensor = 203
end if
if ((local_sensor == 15) .and. (platform == 4) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 4
  reportype = 3002
  sensor = 203
end if
if ((local_sensor == 10) .and. (platform == 249) .and. &
(bufrtype == 5) .and. (subtype == 49) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4001
end if
if ((local_sensor == 22) .and. (platform == 252) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4002
end if
if ((local_sensor == 22) .and. (platform == 253) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4003
end if
if ((local_sensor == 22) .and. (platform == 254) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4004
end if
if ((local_sensor == 22) .and. (platform == 255) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4005
  sensor = 615
end if
if ((local_sensor == 22) .and. (platform == 256) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4006
  sensor = 615
end if
if ((local_sensor == 20) .and. (platform == 54) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4007
  sensor = 205
end if
if ((local_sensor == 20) .and. (platform == 54) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4008
  sensor = 205
end if
if ((local_sensor == 21) .and. (platform == 56) .and. &
(bufrtype == 5) .and. (subtype == 189) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4009
  sensor = 207
end if
if ((local_sensor == 24) .and. (platform == 171) .and. &
(bufrtype == 5) .and. (subtype == 189) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4010
  sensor = 294
end if
if ((local_sensor == 170) .and. (platform == 2) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5001
  sensor = 170
end if
if ((local_sensor == 21) .and. (platform == 55) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5002
  sensor = 207
end if
if ((local_sensor == 207) .and. (platform == 56) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5003
  sensor = 207
end if
if ((local_sensor == 387) .and. (platform == 785) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5004
  sensor = 387
end if
if ((local_sensor == 394) .and. (platform == 785) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5005
  sensor = 384
end if
if ((local_sensor == 624) .and. (platform == 201) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5006
  sensor = 624
end if
if ((local_sensor == 624) .and. (platform == 203) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5007
  sensor = 624
end if
if ((local_sensor == 624) .and. (platform == 205) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5008
  sensor = 624
end if
if ((local_sensor == 624) .and. (platform == 207) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5009
  sensor = 624
end if
if ((local_sensor == 624) .and. (platform == 208) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5010
  sensor = 624
end if
if ((local_sensor == 624) .and. (platform == 209) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5011
  sensor = 624
end if
if ((local_sensor == 624) .and. (platform == 223) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5012
  sensor = 624
end if
if ((local_sensor == 220) .and. (platform == 4) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5013
  sensor = 220
end if
if ((local_sensor == 175) .and. (platform == 60) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5014
  sensor = 175
end if
if ((local_sensor == 172) .and. (platform == 60) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5015
  sensor = 172
end if
if ((local_sensor == 161) .and. (platform == 60) .and. &
(bufrtype == 3) .and. (subtype == 212) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 6
  reportype = 5016
  sensor = 161
end if
if ((local_sensor == 431) .and. (platform == 321) .and. &
(bufrtype == 3) .and. (subtype == 212) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 6
  reportype = 5017
  sensor = 431
end if
if ((local_sensor == 624) .and. (platform == 767) .and. &
(bufrtype == 3) .and. (subtype == 212) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 6
  reportype = 5018
  sensor = 624
end if
if ((local_sensor == 172) .and. (platform == 60) .and. &
(bufrtype == 3) .and. (subtype == 212) .and. (obstype == 7) .and. (codetype == 214)) then 
  groupid = 7
  reportype = 6001
  sensor = 172
end if
if ((local_sensor == 174) .and. (platform == 60) .and. &
(bufrtype == 3) .and. (subtype == 212) .and. (obstype == 7) .and. (codetype == 214)) then 
  groupid = 7
  reportype = 6002
  sensor = 174
end if
if ((platform == 4) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7001
end if
if ((platform == 41) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7002
end if
if ((platform == 722) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7003
end if
if ((platform == 740) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7004
end if
if ((platform == 741) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7005
end if
if ((platform == 742) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7006
end if
if ((platform == 743) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7007
end if
if ((platform == 744) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7008
end if
if ((platform == 745) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7009
end if
if ((platform == 59) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8001
end if
if ((platform == 50) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8002
end if
if ((platform == 51) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8003
end if
if ((platform == 52) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8014
end if
if ((platform == 53) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8005
end if
if ((platform == 54) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8006
end if
if ((platform == 55) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8007
end if
if ((platform == 56) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8008
end if
if ((platform == 152) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8009
end if
if ((platform == 171) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8010
end if
if ((platform == 253) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8011
end if
if ((platform == 254) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8012
end if
if ((platform == 255) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8013
end if
if ((platform == 256) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8014
end if
if ((platform == 206) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8015
end if
if ((platform == 207) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8016
end if
if ((platform == 208) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8017
end if
if ((platform == 209) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8018
end if
if ((platform == 223) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8019
end if
if ((platform == 783) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8020
end if
if ((platform == 784) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8021
end if
if ((platform == 513) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8022
end if
if ((platform == 514) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8023
end if
if ((platform == 515) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8024
end if
if ((local_sensor == 150) .and. (platform == 1) .and. &
(bufrtype == 12) .and. (subtype == 8) .and. (obstype == 9) .and. (codetype == 8)) then 
  groupid = 10
  reportype = 9001
  sensor = 150
end if
if ((local_sensor == 150) .and. (platform == 1) .and. &
(bufrtype == 12) .and. (subtype == 122) .and. (obstype == 9) .and. (codetype == 122)) then 
  groupid = 10
  reportype = 9002
  sensor = 150
end if
if ((local_sensor == 150) .and. (platform == 2) .and. &
(bufrtype == 12) .and. (subtype == 122) .and. (obstype == 9) .and. (codetype == 122)) then 
  groupid = 10
  reportype = 9003
  sensor = 150
end if
if ((local_sensor == 313) .and. (platform == 281) .and. &
(bufrtype == 12) .and. (subtype == 137) .and. (obstype == 9) .and. (codetype == 301)) then 
  groupid = 10
  reportype = 9004
  sensor = 313
end if
if ((local_sensor == 190) .and. (platform == 4) .and. &
(bufrtype == 12) .and. (subtype == 139) .and. (obstype == 9) .and. (codetype == 139)) then 
  groupid = 10
  reportype = 9005
  sensor = 190
end if
if ((local_sensor == 6) .and. (platform == 240) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10001
  sensor = 905
end if
if ((local_sensor == 6) .and. (platform == 241) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10002
  sensor = 905
end if
if ((local_sensor == 6) .and. (platform == 242) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10003
  sensor = 905
end if
if ((local_sensor == 6) .and. (platform == 243) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10004
  sensor = 905
end if
if ((local_sensor == 6) .and. (platform == 244) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10005
  sensor = 905
end if
if ((local_sensor == 6) .and. (platform == 246) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10006
  sensor = 905
end if
if ((local_sensor == 6) .and. (platform == 247) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10007
  sensor = 905
end if
if ((local_sensor == 6) .and. (platform == 248) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10008
  sensor = 905
end if
if ((local_sensor == 6) .and. (platform == 241) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 11
  reportype = 10009
  sensor = 905
end if
if ((local_sensor == 6) .and. (platform == 242) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 11
  reportype = 10010
  sensor = 905
end if
if ((local_sensor == 6) .and. (platform == 243) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 11
  reportype = 10011
  sensor = 905
end if
if ((local_sensor == 6) .and. (platform == 244) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 11
  reportype = 10012
  sensor = 905
end if
if ((local_sensor == 6) .and. (platform == 246) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 11
  reportype = 10013
  sensor = 905
end if
if ((local_sensor == 6) .and. (platform == 247) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 11
  reportype = 10014
  sensor = 905
end if
if ((local_sensor == 6) .and. (platform == 248) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 11
  reportype = 10015
  sensor = 905
end if
if ((local_sensor == 16) .and. (platform == 4) .and. &
(bufrtype == 3) .and. (subtype == 240) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 12
  reportype = 11001
  sensor = 221
end if
if ((local_sensor == 11) .and. (platform == 784) .and. &
(bufrtype == 3) .and. (subtype == 57) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 13
  reportype = 12001
  sensor = 420
end if
if ((local_sensor == 10) .and. (platform == 249) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 14
  reportype = 13001
  sensor = 908
end if
if ((local_sensor == 9) .and. (platform == 282) .and. &
(bufrtype == 3) .and. (subtype == 129) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 15
  reportype = 14001
  sensor = 365
end if
if ((local_sensor == 9) .and. (platform == 282) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 15
  reportype = 14002
  sensor = 365
end if
if ((local_sensor == 17) .and. (platform == 784) .and. &
(bufrtype == 3) .and. (subtype == 59) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 16
  reportype = 15001
  sensor = 479
end if
if ((local_sensor == 17) .and. (platform == 784) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 16
  reportype = 15002
  sensor = 479
end if
if ((bufrtype == 0) .and. (subtype == 3) .and. (obstype == 1) .and. (codetype == 14)) then 
  groupid = 17
  reportype = 16001
end if
if ((bufrtype == 0) .and. (subtype == 1) .and. (obstype == 1) .and. (codetype == 11)) then 
  groupid = 17
  reportype = 16002
end if
if ((bufrtype == 0) .and. (subtype == 9) .and. (obstype == 1) .and. (codetype == 11)) then 
  groupid = 17
  reportype = 16003
end if
if ((bufrtype == 0) .and. (subtype == 140) .and. (obstype == 1) .and. (codetype == 140)) then 
  groupid = 17
  reportype = 16004
end if
if ((bufrtype == 1) .and. (subtype == 21) .and. (obstype == 4) .and. (codetype == 165)) then 
  groupid = 17
  reportype = 16005
end if
if ((bufrtype == 1) .and. (subtype == 13) .and. (obstype == 1) .and. (codetype == 24)) then 
  groupid = 17
  reportype = 16006
end if
if ((bufrtype == 1) .and. (subtype == 19) .and. (obstype == 1) .and. (codetype == 23)) then 
  groupid = 17
  reportype = 16007
end if
if ((bufrtype == 1) .and. (subtype == 11) .and. (obstype == 1) .and. (codetype == 21)) then 
  groupid = 17
  reportype = 16008
end if
if ((bufrtype == 1) .and. (subtype == 9) .and. (obstype == 1) .and. (codetype == 21)) then 
  groupid = 17
  reportype = 16009
end if
if ((bufrtype == 1) .and. (subtype == 22) .and. (obstype == 4) .and. (codetype == 63)) then 
  groupid = 17
  reportype = 16010
end if
if ((bufrtype == 1) .and. (subtype == 23) .and. (obstype == 4) .and. (codetype == 64)) then 
  groupid = 17
  reportype = 16011
end if
if ((bufrtype == 1) .and. (subtype == 110) .and. (obstype == 1) .and. (codetype == 110)) then 
  groupid = 17
  reportype = 16012
end if
if ((bufrtype == 2) .and. (subtype == 91) .and. (obstype == 6) .and. (codetype == 32)) then 
  groupid = 17
  reportype = 16013
end if
if ((bufrtype == 2) .and. (subtype == 92) .and. (obstype == 6) .and. (codetype == 33)) then 
  groupid = 17
  reportype = 16014
end if
if ((bufrtype == 2) .and. (subtype == 95) .and. (obstype == 6) .and. (codetype == 34)) then 
  groupid = 17
  reportype = 16015
end if
if ((bufrtype == 2) .and. (subtype == 96) .and. (obstype == 6) .and. (codetype == 34)) then 
  groupid = 17
  reportype = 16016
end if
if ((bufrtype == 2) .and. (subtype == 96) .and. (obstype == 6) .and. (codetype == 134)) then 
  groupid = 17
  reportype = 16017
end if
if ((bufrtype == 2) .and. (subtype == 96) .and. (obstype == 6) .and. (codetype == 131)) then 
  groupid = 17
  reportype = 16018
end if
if ((bufrtype == 2) .and. (subtype == 102) .and. (obstype == 5) .and. (codetype == 36)) then 
  groupid = 17
  reportype = 16019
end if
if ((bufrtype == 2) .and. (subtype == 103) .and. (obstype == 5) .and. (codetype == 135)) then 
  groupid = 17
  reportype = 16020
end if
if ((bufrtype == 2) .and. (subtype == 106) .and. (obstype == 5) .and. (codetype == 37)) then 
  groupid = 17
  reportype = 16021
end if
if ((bufrtype == 2) .and. (subtype == 101) .and. (obstype == 5) .and. (codetype == 35)) then 
  groupid = 17
  reportype = 16022
end if
if ((bufrtype == 2) .and. (subtype == 104) .and. (obstype == 5) .and. (codetype == 39)) then 
  groupid = 17
  reportype = 16023
end if
if ((bufrtype == 2) .and. (subtype == 105) .and. (obstype == 5) .and. (codetype == 40)) then 
  groupid = 17
  reportype = 16024
end if
if ((bufrtype == 2) .and. (subtype == 96) .and. (obstype == 6) .and. (codetype == 134)) then 
  groupid = 17
  reportype = 16025
end if
if ((bufrtype == 4) .and. (subtype == 142) .and. (obstype == 2) .and. (codetype == 141)) then 
  groupid = 17
  reportype = 16026
end if
if ((bufrtype == 4) .and. (subtype == 141) .and. (obstype == 2) .and. (codetype == 41)) then 
  groupid = 17
  reportype = 16027
end if
if ((bufrtype == 4) .and. (subtype == 143) .and. (obstype == 2) .and. (codetype == 241)) then 
  groupid = 17
  reportype = 16028
end if
if ((bufrtype == 4) .and. (subtype == 144) .and. (obstype == 2) .and. (codetype == 144)) then 
  groupid = 17
  reportype = 16029
end if
if ((bufrtype == 4) .and. (subtype == 145) .and. (obstype == 2) .and. (codetype == 145)) then 
  groupid = 17
  reportype = 16030
end if
if ((bufrtype == 253) .and. (subtype == 164) .and. (obstype == 8) .and. (codetype == 180)) then 
  groupid = 17
  reportype = 16031
end if
if ((bufrtype == 3) .and. (subtype == 161) .and. (obstype == 8) .and. (codetype == 180)) then 
  groupid = 17
  reportype = 16032
end if
if ((bufrtype == 5) .and. (subtype == 82) .and. (obstype == 3) .and. (codetype == 88)) then 
  groupid = 17
  reportype = 16033
end if
if ((bufrtype == 5) .and. (subtype == 83) .and. (obstype == 3) .and. (codetype == 88)) then 
  groupid = 17
  reportype = 16034
end if
if ((bufrtype == 5) .and. (subtype == 84) .and. (obstype == 3) .and. (codetype == 88)) then 
  groupid = 17
  reportype = 16035
end if
if ((bufrtype == 5) .and. (subtype == 85) .and. (obstype == 3) .and. (codetype == 88)) then 
  groupid = 17
  reportype = 16036
end if
if ((bufrtype == 3) .and. (subtype == 61) .and. (obstype == 7) .and. (codetype == 86)) then 
  groupid = 17
  reportype = 16037
end if
if ((bufrtype == 3) .and. (subtype == 62) .and. (obstype == 7) .and. (codetype == 86)) then 
  groupid = 17
  reportype = 16038
end if
if ((bufrtype == 3) .and. (subtype == 63) .and. (obstype == 7) .and. (codetype == 86)) then 
  groupid = 17
  reportype = 16039
end if
if ((bufrtype == 3) .and. (subtype == 65) .and. (obstype == 7) .and. (codetype == 86)) then 
  groupid = 17
  reportype = 16040
end if
if ((bufrtype == 3) .and. (subtype == 71) .and. (obstype == 7) .and. (codetype == 186)) then 
  groupid = 17
  reportype = 16041
end if
if ((bufrtype == 3) .and. (subtype == 72) .and. (obstype == 7) .and. (codetype == 186)) then 
  groupid = 17
  reportype = 16042
end if
if ((bufrtype == 3) .and. (subtype == 73) .and. (obstype == 7) .and. (codetype == 186)) then 
  groupid = 17
  reportype = 16043
end if
if ((bufrtype == 3) .and. (subtype == 75) .and. (obstype == 7) .and. (codetype == 186)) then 
  groupid = 17
  reportype = 16044
end if
if ((local_sensor == 18) .and. (platform == 46) .and. &
(bufrtype == 30) .and. (subtype == 203) .and. (obstype == 7) .and. (codetype == 400)) then 
  groupid = 19
  reportype = 18001
  sensor = 176
end if
if ((local_sensor == 30) .and. (platform == 953) .and. &
(bufrtype == 3) .and. (subtype == 156) .and. (obstype == 7) .and. (codetype == 215)) then 
  groupid = 20
  reportype = 19001
  sensor = 283
end if
!*AFwrite(0,*) 'map_reportype: bufrtype= ', bufrtype,' subtype= ',subtype,' obstype = ', obstype,' codetype = ', codetype, &
!*AF            ' platform = ',platform, 'local_sensor = ', local_sensor, ' groupid = ', groupid, ' reportype = ', reportype, &
!*AF            ' sensor = ', sensor
end subroutine map_reportype
