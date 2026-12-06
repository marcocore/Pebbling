#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include "gfa.h"
#include "pcpeb.h"

int main(int argc, char *argv[]) {
    if (argc != 2) {
        fprintf(stderr, "Usage: %s <graph.gfa>\n", argv[0]);
        return 1;
    }

    PCpebData *data = pcpeb_init(argv[1]);
    if (!data) {
        fprintf(stderr, "Error: cannot init PCpeb\n");
        return 1;
    }

    pcpeb_msp(data);

    pcpeb_free(data);

    return 0;
}