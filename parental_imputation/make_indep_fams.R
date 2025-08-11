library(data.table)
library(tidyverse)
library(haven)


kin = fread("king.degree3.kin0")
d3 = kin %>% filter(InfType %in% c("2nd","3rd"))
trios = kin[ID1 %in% d3$ID1] %>% group_by(ID1) %>% summarise(PO = sum(InfType == "PO")) %>% filter(PO == 2)
