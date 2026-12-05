#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include "gfa.h"
#include "PCpebbling.h"

int main(int argc, char *argv[])
{
    if (argc != 2) {
        fprintf(stderr, "Usage: %s <graph.gfa>\n", argv[0]);
        return 1;
    }

    PCpebData *data = set_PCpebbling(argv[1]);
    if (!data) {
        fprintf(stderr, "Error: cannot init PCpeb\n");
        return 1;
    }

    free_PCpebbling(data);

    return 0;
}