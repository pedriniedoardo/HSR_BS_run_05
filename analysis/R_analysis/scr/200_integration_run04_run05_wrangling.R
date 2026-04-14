meta_minimal %>%
  filter(run == "run04") %>%
  group_by(harmonized_donor2,expertAnno.l1_old) %>%
  summarise(n = n()) %>%
  pivot_wider(names_from = harmonized_donor2,values_from = n)

meta_minimal %>%
  filter(run == "run04") %>%
  group_by(harmonized_donor2,treat_full) %>%
  summarise(n = n()) %>%
  pivot_wider(names_from = harmonized_donor2,values_from = n)

meta_minimal %>%
  filter(run == "run04") %>%
  group_by(expertAnno.l1_old) %>%
  summarise(n = n()) %>%
  mutate(tot = sum(n)) %>%
  mutate(prop = n/tot) %>%
  arrange(desc(prop))

DimPlot(scobj_run04,label = T,raster = F,group.by = "expertAnno.l1",split.by = "treat_full",ncol = 3)

# -------------------------------------------------------------------------
meta_minimal %>%
  filter(run == "run05") %>%
  group_by(harmonized_donor2,expertAnno.l1_old) %>%
  summarise(n = n()) %>%
  pivot_wider(names_from = harmonized_donor2,values_from = n)

meta_minimal %>%
  filter(run == "run05") %>%
  group_by(harmonized_donor2,treat_full) %>%
  summarise(n = n()) %>%
  pivot_wider(names_from = harmonized_donor2,values_from = n)

meta_minimal %>%
  filter(run == "run05") %>%
  group_by(expertAnno.l1_old) %>%
  summarise(n = n()) %>%
  mutate(tot = sum(n)) %>%
  mutate(prop = n/tot) %>%
  arrange(desc(prop))

DimPlot(scobj_run05,label = T,raster = T,group.by = "expertAnno.l1")
DimPlot(scobj_run05,label = T,raster = F,group.by = "expertAnno.l1",split.by = "treat_full",ncol = 3)

