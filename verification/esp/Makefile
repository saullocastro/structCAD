# needs: source env.sh
esp_sens: esp_sens.c
	gcc -std=gnu99 -O2 -Wall -D$(ESP_ARCH) -DREVISION=8.0 -I$(ESP_ROOT)/include $< -o $@ -L$(ESP_ROOT)/lib -locsm -legads -lm
