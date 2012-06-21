//
// === TYPE and TABLE definitions for the ERA-40 PREODB ===
//
// As of 28-Sep-1999 : by ECMWF/ERA-40 group
//
//
// The present TABLE hierarchy
// ===========================
//
//
//
//                   +--> bufr
//                   |
//                   ^
//                   |
//    desc --> hdr --+--> body
//         
//         

// 
// === Global $-variables ===
//

#include "mdi.inc"
#include "obstype.inc"
#include "varno.inc"
#include "vertco_type.inc"
#include "ppcode.inc"

// For fixed dimensioning of some arrays in data layout :

SET $MAXDESC = 10;         // No. of string-words (x8 bytes) per fulldesc
SET $MAXDUPL = 16;         // Max. no. of different duplicate criterias (<= 32)

//
// === TYPE definitions ===
//

TYPEDEF FLAG_t AS (
	invalid		bit1,

	invalid_date	bit1,
	invalid_time	bit1,

	invalid_lat	bit1,
	invalid_lon	bit1,
	invalid_stalt	bit1,

	invalid_statid 	bit1,
	invalid_bufr	bit1,

	passive		bit1,

	duplicate	bit1,

	_reserved	bit6,

	dupl[$MAXDUPL] 	bit1,
);

TYPEDEF obschar_t = (
  codetype bit9,                        // OBS. CODE TYPE 
  instype bit10,                        // INS. TYPE 
  retrtype bit6,                        // RETRIEVAL TYPE 
  geoarea bit6,                         // GEOGRAPHICAL AREA 
);

//
// === TABLE definitions ===
//


//----------------------------------//
//  #####   ######   ####    ####   //
//  #    #  #       #       #    #  //
//  #    #  #####    ####   #       //
//  #    #  #            #  #       //
//  #    #  #       #    #  #    #  //
//  #####   ######   ####    ####   //
//----------------------------------//


CREATE TABLE desc AS (
	source		string,
	version		pk9int,
	acl		pk9int, 	// Access control list (0=no, 0>has restrictions)

	andate		YYYYMMDD,
	antime		HHMMSS,

	creadate	YYYYMMDD,
	creatime	HHMMSS,
	creaby		string,

	moddate		YYYYMMDD,
	modtime		HHMMSS,
	modby		string,

// Links
	hdr		@LINK,

// Make sure the $MAXDESC equals to no. of "fulldesc_" -entries
	fulldesc[$MAXDESC] string,
);


//--------------------------//
//  #    #  #####   #####   //
//  #    #  #    #  #    #  //
//  ######  #    #  #    #  //
//  #    #  #    #  #####   //
//  #    #  #    #  #   #   //
//  #    #  #####   #    #  //
//--------------------------//


CREATE TABLE hdr AS (
  sortbox pk9int,			// Box-id pre-calculated from (lat,lon) on 1x1 grid

  subclass pk9int,                      // 2ndry source

  seqno int,                            // OBSERVATION SEQUENCE

  obstype pk2int,                       // OBSERVATION TYPE (CMA)
  obschar OBSCHAR_t,                    // OBSERVATION CHARACTERISTICS (CMA)

  RDBtype pk5int,                       // RDB-type (BUFR)
  subtype pk5int,                       // Sub-type (BUFR)
  bufrtype pk5int,                      // BUFR-type (BUFR)

  date YYYYMMDD,                        // OBS. DATE
  time HHMMSS,                          // OBS. EXACT TIME

  statid string,                        // STATION ID
  lat real4,                            // LATITUDE (in degrees: -90..+90)
  lon real4,                            // LONGITUDE (in degrees: -180..+180)
  stalt pk9real,                        // ALTITUDE

  flag FLAG_t,                          // PREODB-flags
  numlev pk5int,			// No. of distinct pressure levels in bodies

  duplseqno[$MAXDUPL] pk9int,           // If > 0, seqno of the duplicate

// Links
	body		@LINK,
	bufr		@LINK,
);



//----------------------------------//
//  #####    ####   #####    #   #  //
//  #    #  #    #  #    #    # #   //
//  #####   #    #  #    #     #    //
//  #    #  #    #  #    #     #    //
//  #    #  #    #  #    #     #    //
//  #####    ####   #####      #    //
//----------------------------------//


CREATE TABLE body AS (
  varno pk5int,                         // VARIABLE NUMBER
  press real8,                          // VERTICAL COORDINATE (pressure or geop. ht)
  obsvalue real8,                       // OBSERVED VARIABLE
  aux1 pk9real,                         // Derived quantity: WSPEED, WDIR, etc..
  vertco_type pk5int,                   // VERTICAL COORDINATE TYPE
  ppcode pk9int,                        // SYNOP PRESSURE CODE
);


//----------------------------------//
//  #####   #    #  ######  #####   //
//  #    #  #    #  #       #    #  //
//  #####   #    #  #####   #    #  //
//  #    #  #    #  #       #####   //
//  #    #  #    #  #       #   #   //
//  #####    ####   #       #    #  //
//----------------------------------//


CREATE TABLE bufr AS (
	msg		bufr,
);


