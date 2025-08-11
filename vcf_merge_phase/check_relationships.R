library(data.table)
library(readxl)
library(haven)
library(tidyverse)

setwd("~/Nuture/vcf_merge_phase/")
# load king inferred pedigrees
king_ped = fread("trios_duos_me_qc.fam")
# convert new parents IDs back to old
parent_ids = fread("old_to_new_parent_ids.2.txt")

king_ped2 = king_ped %>% left_join(parent_ids, "V4") %>% select(fam_id = V1.x,kid_id = V2.x,V4 = V3.x,motherid_new = V4, motherid_old = V2.y) %>%
  left_join(parent_ids, "V4") %>% select(fam_id, kid_id,fatherid_new = V4, motherid_new, fatherid_old = V2, motherid_old)
  
king_ped2[is.na(king_ped2)] = 0

# load claudia pedigrees
claud_ped = read_sav("SelectionGWA_ChildParentKinship_28022023.sav") %>% arrange(IDC, PARENT) %>% mutate(uniq_id = paste0(IDC,PARENT)) %>% distinct(uniq_id, .keep_all=T)

king_ped3 = king_ped2 %>% select(kid_id,fatherid_old,motherid_old) %>% pivot_longer(!kid_id, values_to = "PARENT") %>%
  filter(kid_id %in% claud_ped$IDC, PARENT != 0, kid_id < 10000) %>% 
  arrange(kid_id, PARENT) %>% mutate(uniq_id = paste0(kid_id,PARENT)) %>% distinct(uniq_id, .keep_all=T)

no_match = claud_ped[!claud_ped$uniq_id %in% king_ped3$uniq_id,]

# Are these no match ids present in my merged file?
check_match = king_ped3[king_ped3$kid_id %in% no_match$IDC,]

 kid_id name         PARENT uniq_id
   <int> <chr>         <dbl> <chr>
1    838 motherid_old    963 838963
2   8335 motherid_old   4351 83354351
3   8335 fatherid_old  18709 833518709


     IDC PARENT uniq_id
   <dbl>  <dbl> <chr>
 1   838  13622 83813622
13  8335   8428 83358428

# Kinship file
838     838     20667   20667   1933189 0.1420  0.0002  0.3217  0.0015  0.2369  0.9984  0.0000  0.4992  PO = 963
838     838     27762   27762   1933189 0.0941  0.0010  0.2391  0.0065  0.0996  0.9772  0.0013  0.4899  PO = 13622
8335    8335    23506   23506   1933189 0.1434  0.0002  0.3344  0.0020  0.2495  0.9959  0.0000  0.4980  PO = 4351
8335    8335    26539   26539   1933189 0.1435  0.0002  0.3345  0.0019  0.2495  0.9959  0.0000  0.4980  PO = 8428
8335    8335    31258   31258   1933189 0.1432  0.0003  0.3330  0.0026  0.2481  0.9961  0.0012  0.4993  PO = 18709
