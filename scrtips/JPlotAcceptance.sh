#!/bin/zsh

version=1.0
script=${0##*/}


if [ -z $JPP_DIR ]; then
    echo "Variable JPP_DIR undefined."
    exit
fi

source $JPP_DIR/setenv.sh $JPP_DIR

set_variable:  FORMAT          GRAPHICS_FORMAT        gif
set_variable+  BATCH           GRAPHICS_BATCH         -B

if do_usage $*; then
    usage "$script <JFit_TOT file> <JDA file> <detector file> <output directory>"
fi

if (( $# != 4 )); then
    fatal "Wrong number of arguments."
fi

set_variable    OUTPUT_JFIT_TOT     $argv[1]
set_variable    OUTPUT_JDA          $argv[2]
set_variable    DETECTOR_FILE       $argv[3]
set_variable    OUTPUT_DIR          $argv[4]

set_variable    NUMBER_OF_PMTS      31

eval `JPrintDetector -a $DETECTOR_FILE -O SUMMARY`

kill_child_processes_at_exit

attach getModule -a $DETECTOR_FILE

for STRING in $STRINGS[*]; do
    for (( FLOOR = $FIRST_FLOOR; $FLOOR <= $LAST_FLOOR; FLOOR += 1 )); do

        sput $STRING $FLOOR
        sget MODULE

        for (( PMT = 0; $PMT < $NUMBER_OF_PMTS; PMT += 1 )); do

            JPlot1D -B \
                -f ${OUTPUT_JFIT_TOT}:${MODULE}\.${(l(2)(0))PMT}\.1ToT  \
                -\> "ToT [ns]"                                           \
                -T "${MODULE}:${(l(2)(0))PMT}"                           \
                -o ${OUTPUT_DIR}/gain_${(l(2)(0))PMT}.$FORMAT            $BATCH

            JPlot1D -B \
                -f ${OUTPUT_JDA}:rate_${MODULE}.${PMT}$                  \
                -X                                                        \
                -\> "Rate [kHz]"                                          \
                -T "${MODULE}:${(l(2)(0))PMT}"                            \
                -o ${OUTPUT_DIR}/rate_${(l(2)(0))PMT}.$FORMAT             $BATCH

            JPlot1D -B \
                -f ${OUTPUT_JDA}:time_${MODULE}.${PMT}$                  \
                -\> "Frame Index"                                         \
                -\^ "Rate [kHz]"                                          \
                -O "hist"                                                 \
                -T "${MODULE}:${(l(2)(0))PMT}"                            \
                -o ${OUTPUT_DIR}/time_${(l(2)(0))PMT}.$FORMAT             $BATCH

        done

        montage \
            -tile 6x6                             \
            -geometry +0+0                        \
            ${OUTPUT_DIR}/gain*.$FORMAT           \
            ${OUTPUT_DIR}/${MODULE}_gain.$FORMAT  >& /dev/null

        montage \
            -tile 6x6                             \
            -geometry +0+0                        \
            ${OUTPUT_DIR}/rate*.$FORMAT           \
            ${OUTPUT_DIR}/${MODULE}_rate.$FORMAT  >& /dev/null

        montage \
            -tile 6x6                             \
            -geometry +0+0                        \
            ${OUTPUT_DIR}/time*.$FORMAT           \
            ${OUTPUT_DIR}/${MODULE}_time.$FORMAT  >& /dev/null

        rm -f ${OUTPUT_DIR}/gain*.$FORMAT
        rm -f ${OUTPUT_DIR}/rate*.$FORMAT
        rm -f ${OUTPUT_DIR}/time*.$FORMAT

    done
done

detach
