/**
* Copyright 1981-2007 ECMWF
* 
* Licensed under the GNU Lesser General Public License which
* incorporates the terms and conditions of version 3 of the GNU
* General Public License.
* See LICENSE and gpl-3.0.txt for details.
*/

/*
// gbyte.c
*/
#include <stdio.h>
#include <stdlib.h>
#include <limits.h>
#include "fortint.h"

/* 
//  Retrieve or store arbitrary bit-size values from or to SWORD-bit words
//
//  Rewritten April 2000, J.D.Chambers, ECMWF.
//
*/

void gbytes_( void *, void *, fortint *, fortint *, fortint *, fortint *);
void gbytes( void *, void *, fortint *, fortint *, fortint *, fortint *);
void gbyte_( void* , void *, fortint *, fortint *);
void gbyte( void* , void *, fortint *, fortint *);
void sbytes_( void* , void *, fortint *, fortint *, fortint *, fortint *);
void sbytes( void* , void *, fortint *, fortint *, fortint *, fortint *);
void sbyte_( void* , void *, fortint *, fortint *);
void sbyte( void* , void *, fortint *, fortint *);

#ifdef INTEGER_8
#define BITS_PER_WORD 64
#else
#define BITS_PER_WORD 32
#endif
#define SWORD BITS_PER_WORD                   /* Word size in bits */

static fortint MASK = -1;                             /* Mask of sword bits */

# define VALUE(p,q,b) \
 (((b)==BITS_PER_WORD ? MASK : ~(MASK<<(b))) & ((p)>>(SWORD-((q)+(b)))))
/*
// Gets a b-bit value, with its leftmost bit at position q
// (q = 0 for most significant bit)
*/

# define MASKVALUE(q,b) \
 ((b)==BITS_PER_WORD ? MASK : (~(MASK<<(b))<<(SWORD-((q)+(b)))))
/*
// Creates a b-bit mask, with its leftmost bit at position q
// (q = 0 for most significant bit)
*/

#ifndef NECSX
void gbytes_(
  void *Source,
  void *Destination,
  fortint *startSkip,
  fortint *bitsPerValue,
  fortint *skipBetweenValues,
  fortint *numberOfValues) {
/*
//  GBYTES: 
//
//   Unpacks values from source to destination.
//
//   Makes an initial skip over bits in source, then skips bits between values.
//
//   startSkip >= 0            Number of bits to be skipped preceding first
//                             value in source
//
//   0 < bitsPerValue < 32     Size in bits of each value
//
//   skipBetweenValues >= 0    Number of bits to be skipped between values
//
//   numberOfValues >= 0       Number of values to be packed/unpacked
//
*/
fortint * source = (fortint *) Source;
fortint * destination = (fortint *) Destination;
fortint nextWord,nextValueFirstBit,next;

  nextWord = 0;
  nextValueFirstBit = *startSkip;
  for (next = 0; next < *numberOfValues; ++next) {
    gbyte_(&source[nextWord],&destination[next],&nextValueFirstBit,bitsPerValue);
    nextValueFirstBit += *bitsPerValue + *skipBetweenValues;
    nextWord += nextValueFirstBit/SWORD;
    nextValueFirstBit %= SWORD;
  }
}
#endif

#ifdef NECSX
void gbytes_(
  void *Source,
  void *Destination,
  fortint *startSkip,
  fortint *bitsPerValue,
  fortint *skipBetweenValues,
  fortint *numberOfValues) {
/*
//  GBYTES: 
//
//   Unpacks values from source to destination.
//
//   Makes an initial skip over bits in source, then skips bits between values.
//
//   startSkip >= 0            Number of bits to be skipped preceding first
//                             value in source
//
//   0 < bitsPerValue < 32     Size in bits of each value
//
//   skipBetweenValues >= 0    Number of bits to be skipped between values
//
//   numberOfValues >= 0       Number of values to be packed/unpacked
//
*/
  fortint * source = (fortint *) Source;
  fortint * destination = (fortint *) Destination;
  fortint nextWord,nextValueFirstBit,next;
  int countOfLeftmostBits,nextword,leftmostBits,startBit,remainingBits;
  int incDest,incSource,iSlice,it,itCount;

  incDest = SWORD;
  incSource = *bitsPerValue + *skipBetweenValues;
  while ( incDest > 1 && ( incSource % 2 ) == 0 ) {
    incDest   = incDest / 2;
    incSource = incSource / 2;
  }
/*
//  GBYTE: 
//
//   Unpacks one value from source to destination.
//
//   nextValueFirstBit >= 0    Number in word of first bit to process
//
//   0 < bitsPerValue < SWORD  Size in bits of each value
//
//   Value may overlap a word boundary
*/
  nextWord = 0;
  nextValueFirstBit = *startSkip;
  for (iSlice = 0; iSlice < incDest; ++iSlice) {

    itCount       = (*numberOfValues+incDest-iSlice-1) / incDest;
    startBit      = nextValueFirstBit;
    remainingBits = *bitsPerValue;

    if (startBit >= SWORD) {
      nextword = startBit/SWORD;
      startBit %= SWORD;
    } else
      nextword=0;

    countOfLeftmostBits = startBit + remainingBits;
    if (countOfLeftmostBits > SWORD) {
      countOfLeftmostBits = SWORD - startBit;
      remainingBits -= countOfLeftmostBits;
#pragma cdir nodep
      for (it = 0; it < itCount; ++it)
        destination[iSlice+it*incDest] =
          (VALUE(source[nextWord+nextword+it*incSource],startBit,countOfLeftmostBits)) << remainingBits;
      startBit = 0;
      nextword++;
    } else
#pragma cdir nodep
      for (it = 0; it < itCount; ++it)
        destination[iSlice+it*incDest] = 0;

#pragma cdir nodep
    for (it = 0; it < itCount; ++it)
      destination[iSlice+it*incDest] = destination[iSlice+it*incDest] +
                     (VALUE(source[nextWord+nextword+it*incSource],startBit,remainingBits));

    nextValueFirstBit += *bitsPerValue + *skipBetweenValues;
    nextWord += nextValueFirstBit/SWORD;
    nextValueFirstBit %= SWORD;
  }
}
#endif

void gbytes(
  void *Source,
  void *Destination,
  fortint *startSkip,
  fortint *bitsPerValue,
  fortint *skipBetweenValues,
  fortint *numberOfValues) {

  gbytes_(Source,Destination,startSkip,bitsPerValue,skipBetweenValues,
          numberOfValues);
}

void gbyte_(
  void* Source,
  void *Destination,
  fortint *nextValueFirstBit,
  fortint *bitsPerValue) {
/*
//  GBYTE: 
//
//   Unpacks one value from source to destination.
//
//   nextValueFirstBit >= 0    Number in word of first bit to process
//
//   0 < bitsPerValue < SWORD  Size in bits of each value
//
//   Value may overlap a word boundary
*/
fortint * source = (fortint *) Source;
fortint * destination = (fortint *) Destination;
fortint countOfLeftmostBits,nextWord,leftmostBits,startBit,remainingBits;

/*
//  Position at start word and bit
*/
  startBit      = *nextValueFirstBit;
  remainingBits = *bitsPerValue;

  if (startBit >= SWORD) {
    nextWord = startBit/SWORD;
    startBit %= SWORD;
  } else
    nextWord=0;

/*
//  If value spans a word boundary, pick up leftmost bits first
*/
  countOfLeftmostBits = startBit + remainingBits;
  if (countOfLeftmostBits > SWORD) {
    countOfLeftmostBits = SWORD - startBit;
    remainingBits -= countOfLeftmostBits;
    leftmostBits =
      (VALUE(source[nextWord],startBit,countOfLeftmostBits)) << remainingBits;
    startBit = 0;
    nextWord++;
  } else
    leftmostBits = 0;

/*
//  Complete value by picking up the rightmost bits
*/
  *destination = leftmostBits +
                 (VALUE(source[nextWord],startBit,remainingBits));

}

void gbyte(
  void* Source,
  void *Destination,
  fortint *nextValueFirstBit,
  fortint *bitsPerValue) {

  gbyte_(Source,Destination,nextValueFirstBit,bitsPerValue);
}

#ifndef NECSX
void sbytes_(
  void* Destination,
  void *Source,
  fortint *startSkip,
  fortint *bitsPerValue,
  fortint *skipBetweenValues,
  fortint *numberOfValues) {
/*
//  SBYTES: 
//
//   Packs values from source to destination.
//
//   Makes an initial skip over bits in source, then skips bits between values.
//
//   startSkip >= 0            Number of bits to be skipped preceding first
//                             value in destination
//
//   0 < bitsPerValue < 32     Size in bits of each value
//
//   skipBetweenValues >= 0    Number of bits to be skipped between values
//
//   numberOfValues >= 0       Number of values to be packed/unpacked
//
*/
fortint * source = (fortint *) Source;
fortint * destination = (fortint *) Destination;
fortint nextWord,nextValueFirstBit,next;

  nextWord = 0;
  nextValueFirstBit = *startSkip;
  for (next = 0; next < *numberOfValues; ++next) {
    sbyte_(&destination[nextWord],&source[next],&nextValueFirstBit,bitsPerValue);
    nextValueFirstBit += *bitsPerValue + *skipBetweenValues;
    nextWord += nextValueFirstBit/SWORD;
    nextValueFirstBit %= SWORD;
  }
}
#endif

#ifdef NECSX
void sbytes_(
  void* Destination,
  void *Source,
  fortint *startSkip,
  fortint *bitsPerValue,
  fortint *skipBetweenValues,
  fortint *numberOfValues) {
/*
//  SBYTES:
//
//   Packs values from source to destination.
//
//   Makes an initial skip over bits in source, then skips bits between values.
//
//   startSkip >= 0            Number of bits to be skipped preceding first
//                             value in destination
//
//   0 < bitsPerValue < 32     Size in bits of each value
//
//   skipBetweenValues >= 0    Number of bits to be skipped between values
//
//   numberOfValues >= 0       Number of values to be packed/unpacked
//
*/
fortint * source = (fortint *) Source;
fortint * destination = (fortint *) Destination;
fortint nextWord,nextValueFirstBit,next;
fortint countOfLeftmostBits,nextword,startBit,remainingBits,rightmostBits;
int incDest,incSource,iSlice,it,itCount;

  nextWord = 0;
  nextValueFirstBit = *startSkip;
  incSource = SWORD;
  incDest = *bitsPerValue + *skipBetweenValues;
  while ( incSource > 1 && ( incDest % 2 ) == 0 ) {
    incSource = incSource / 2;
    incDest   = incDest / 2;
  }
/*
//  SBYTE:
//
//   Packs one value from source to destination.
//
//   nextValueFirstBit >= 0    Number in word of first bit to store
//
//   0 < bitsPerValue < SWORD  Size in bits of each value
//
//   Value may overlap a word boundary
//
*/
/*
//  Position at start word and bit
*/
  for (iSlice = 0; iSlice < incSource; ++iSlice) {
  itCount = (*numberOfValues+incSource-iSlice-1) / incSource;
  startBit = nextValueFirstBit;
  remainingBits = *bitsPerValue;

  if (startBit >= SWORD) {
    nextword = startBit / SWORD;
    startBit %= SWORD;
  } else
    nextword = 0;

/*
//  If value spans a word boundary, store leftmost bits first
*/
  countOfLeftmostBits = startBit + remainingBits;
  if (countOfLeftmostBits > SWORD) {
    countOfLeftmostBits = SWORD - startBit;
    startBit = SWORD - remainingBits;
    remainingBits -= countOfLeftmostBits;
    if(itCount<8) {
#pragma cdir novector
    for (it = 0; it < itCount; ++it)
    destination[nextWord+nextword+it*incDest] =
      ((destination[nextWord+nextword+it*incDest] >> countOfLeftmostBits) << countOfLeftmostBits)
      + (VALUE(source[iSlice+it*incSource],startBit,countOfLeftmostBits));
    }
    else {
#pragma cdir nodep
    for (it = 0; it < itCount; ++it)
    destination[nextWord+nextword+it*incDest] =
      ((destination[nextWord+nextword+it*incDest] >> countOfLeftmostBits) << countOfLeftmostBits)
      + (VALUE(source[iSlice+it*incSource],startBit,countOfLeftmostBits));
    }
    startBit = 0;
    nextword++;
  }

/*
//  Complete value by storing the rightmost bits
*/
  if(itCount<8) {
#pragma cdir novector
  for (it = 0; it < itCount; ++it) {
  rightmostBits = VALUE(source[iSlice+it*incSource],SWORD-remainingBits,remainingBits);
  destination[nextWord+nextword+it*incDest] =
    (destination[nextWord+nextword+it*incDest] & ~MASKVALUE(startBit,remainingBits))
    + (rightmostBits << SWORD-(remainingBits+startBit));
  }
  }
  else {
#pragma cdir nodep
  for (it = 0; it < itCount; ++it) {
  rightmostBits = VALUE(source[iSlice+it*incSource],SWORD-remainingBits,remainingBits);
  destination[nextWord+nextword+it*incDest] =
    (destination[nextWord+nextword+it*incDest] & ~MASKVALUE(startBit,remainingBits))
    + (rightmostBits << SWORD-(remainingBits+startBit));
  }
  }
    nextValueFirstBit += *bitsPerValue + *skipBetweenValues;
    nextWord += nextValueFirstBit/SWORD;
    nextValueFirstBit %= SWORD;
  }
}
#endif

void sbytes(
  void* Destination,
  void *Source,
  fortint *startSkip,
  fortint *bitsPerValue,
  fortint *skipBetweenValues,
  fortint *numberOfValues) {

  sbytes_(Destination,Source,startSkip,bitsPerValue,skipBetweenValues,
          numberOfValues);
}

void sbyte_(
  void* Destination,
  void *Source,
  fortint *nextValueFirstBit,
  fortint *bitsPerValue) {
/*
//  SBYTE: 
//
//   Packs one value from source to destination.
//
//   nextValueFirstBit >= 0    Number in word of first bit to store
//
//   0 < bitsPerValue < SWORD  Size in bits of each value
//
//   Value may overlap a word boundary
//
*/
fortint * source = (fortint *) Source;
fortint * destination = (fortint *) Destination;
fortint countOfLeftmostBits,nextWord,startBit,remainingBits,rightmostBits;

/*
//  Position at start word and bit
*/
  startBit = *nextValueFirstBit;
  remainingBits = *bitsPerValue;

  if (startBit >= SWORD) {
    nextWord = startBit / SWORD;
    startBit %= SWORD;
  } else
    nextWord = 0;

/*
//  If value spans a word boundary, store leftmost bits first
*/
  countOfLeftmostBits = startBit + remainingBits;
  if (countOfLeftmostBits > SWORD) {
    countOfLeftmostBits = SWORD - startBit;
    startBit = SWORD - remainingBits;
    remainingBits -= countOfLeftmostBits;
    destination[nextWord] =
      ((destination[nextWord] >> countOfLeftmostBits) << countOfLeftmostBits)
      + (VALUE(*source,startBit,countOfLeftmostBits));
    startBit = 0;
    nextWord++;
  }

/*
//  Complete value by storing the rightmost bits
*/
  rightmostBits = VALUE(*source,SWORD-remainingBits,remainingBits);
  destination[nextWord] =
    (destination[nextWord] & ~MASKVALUE(startBit,remainingBits))
    + (rightmostBits << SWORD-(remainingBits+startBit));

}

void sbyte(
  void* Destination,
  void *Source,
  fortint *nextValueFirstBit,
  fortint *bitsPerValue) {

  sbyte_(Destination,Source,nextValueFirstBit,bitsPerValue);
}
