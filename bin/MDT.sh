#!/bin/bash
# ====================================================================
# PLinOpt: C++ routines handling linear, bilinear & trilinear programs
# Authors: J-G. Dumas, B. Grenet, C. Pernet, A. Sedoglavic
# ====================================================================
# ====================================================================
# Tests: matrix/polynomial multiplications
# ====================================================================

if [ "$#" -ge 1 ]; then
    fics=("$@")
else
    fics=(data/*x*x*_L.sms)
    # Do not test polynomial files automatically yet
    fics=(${fics[@]//*-X_*})
    # Do not test ALT/CoB for MM
    fics=(${fics[@]//*ALT*})
    fics=(${fics[@]//*CoB*})
    # Do not test large files automatically
    fics=(${fics[@]//*32x32x32*})
    fics=(${fics[@]//*1*x1*x1*})
fi

BINDRS=(./ ./bin `dirname $0` `which $0| xargs dirname`)

for dir in ${BINDRS[@]}
do
  if [ -x ${dir}/MMchecker ]; then
      echo "Found executables in ${dir}"
      BINDIR=${dir}
      break
  fi
done

MMCHK=${BINDIR}/MMchecker
PMCHK=${BINDIR}/PMchecker
ALCHK=${MMCHK}

let tries=${#fics[@]}
let current=0
let success=0

for ficL in ${fics[@]}
do
    if [ -e ${fic} ]; then
	ficR=(${ficL/_L.sms/_R.sms})
	ficP=(${ficL/_L.sms/_P.sms})
	MFLG=""
	name=$(basename ${ficL})
	if [[ "$name" == "2x2x2_7_DPS-accurate_L.sms" ]]; then
	    MFLG="-r 1013 2 3"
	else
	    modtwo=(${name//*mod_2*})
	    modtwo=(${modtwo//*mod2*})
	    if [[ "$modtwo" == "" ]]; then
		MFLG="-m 2"
	    fi
	    polmul=(${name//*o*o*_L.sms/})
	    if [[ "$polmul" == "" ]]; then
		ALCHK=${PMCHK}
	    fi
	fi
	let current=1+${current}
	${ALCHK} ${MFLG} ${ficL} ${ficR} ${ficP}
	if [ $? -eq 0 ]; then
	    let success=1+${success}
	fi
	echo -n "${ALCHK} ${MFLG} ${ficL/_L.sms/_{L,R,P}.sms}: "
	echo -ne "\033[1;93mSUCCESS: "
	if [ ${success} -ne ${current} ]; then
	    echo -ne "\033[1;91m"
	fi
	echo -e "${success} \033[1;93m/ ${tries}\033[0m"
    fi
done

if [ ${success} -ne ${current} ]; then
    echo -e "\033[1;91m*** ERROR *** $((current -${success}))/${tries}\033[0m"
else
    echo -e "\033[1;92mSUCCESS: ${success}/${tries}\033[0m"
fi
