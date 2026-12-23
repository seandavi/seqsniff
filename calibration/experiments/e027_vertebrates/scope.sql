-- E027: which metagenome-like runs in SRA come from vertebrates.
-- In:  scope_all.parquet, one row per public run whose source or organism says metagenome
--      (made 2026-12-23 from the omicidx release of 2026-12-22), with the sample's host text;
--      tax/{nodes,names}.dmp from NCBI. Out: runs.parquet, with `grp`.
-- .dmp fields are tab-padded and DuckDB's trim() strips only spaces, hence trim(x, e'\t ').
CREATE MACRO t(x) AS trim(x, e'\t ');
CREATE TABLE nodes AS SELECT t(a)::int id, t(b)::int parent FROM read_csv('tax/nodes.dmp', delim='|', header=false, quote='', all_varchar=true, names=['a','b','c','d','e','f','g','h','i','j','k','l','m','n'], null_padding=true, strict_mode=false);
CREATE TABLE names AS SELECT t(a)::int id, lower(t(b)) nm FROM read_csv('tax/names.dmp', delim='|', header=false, quote='', all_varchar=true, names=['a','b','c','d','e'], null_padding=true, strict_mode=false);
CREATE TABLE vert AS WITH RECURSIVE v AS (SELECT 7742 id UNION SELECT n.id FROM nodes n JOIN v ON n.parent = v.id) SELECT id FROM v;
CREATE TABLE nm AS SELECT nm, bool_and(id IN (FROM vert)) v, bool_or(id = 9606) h FROM (SELECT id, nm FROM names UNION ALL SELECT id, id::varchar FROM nodes) GROUP BY nm;
SELECT count(*) AS names, sum(v::int) AS vertebrate_names, (SELECT v FROM nm WHERE nm = 'danio rerio') AS zebrafish_ok FROM nm;
CREATE MACRO hum(x) AS regexp_matches(x, '\b(humans?|homo|patients?|infants?|children)\b');
CREATE MACRO vrt(x) AS regexp_matches(x, '\b(mouse|mice|murine|mus musculus|rats?|rattus|pigs?|piglets?|swine|porcine|sus scrofa|sows?|cows?|cattle|bovine|dairy|bos|calf|calves|steers?|heifers?|buffalo|yaks?|sheep|ovine|lambs?|goats?|caprine|chickens?|broilers?|hens?|gallus|poultry|turkeys?|ducks?|goose|geese|birds?|avian|dogs?|canine|canis|cats?|feline|felis|horses?|equine|equus|rabbits?|hamsters?|guinea pigs?|primates?|monkeys?|macaques?|macaca|baboons?|chimpanzees?|gorillas?|lemurs?|bats?|deer|bears?|pandas?|fish|zebrafish|salmon|trout|carp|tilapia|sharks?|frogs?|toads?|amphibians?|salamanders?|lizards?|snakes?|reptiles?|turtles?|tortoises?|crocodiles?|whales?|dolphins?|seals?|mammals?|ruminants?|rodents?|marsupials?|koalas?|camels?|alpacas?|rumen)\b');
CREATE MACRO generic(o) AS regexp_matches(o, '^(gut|feces|oral|skin|vaginal|respiratory tract|upper respiratory tract|lung|milk|stomach|nasopharyngeal|urine|urinary tract|blood|eye|intestine|saliva|wound|tracheal|nasal|semen|placenta|ear|liver|bile|brain|metagenome)( metagenome)?$');
CREATE TABLE c AS SELECT s.* EXCLUDE (grp), s.grp AS keyword_grp,
  CASE WHEN hum(org) OR hn.h OR hum(hst) OR o2.h THEN 'human'
       WHEN o2.v OR vrt(org) OR hn.v THEN 'other vertebrate'
       WHEN hn.nm IS NULL AND vrt(hst) THEN 'other vertebrate'
       WHEN hn.nm IS NOT NULL THEN 'not vertebrate'
       WHEN generic(org) THEN 'body site or generic, no host given'
       ELSE 'not vertebrate' END grp
FROM (SELECT *, lower(coalesce(organism, '')) org, lower(coalesce(host, '')) hst FROM 'scope_all.parquet') s
LEFT JOIN nm hn ON hn.nm = s.hst LEFT JOIN nm o2 ON o2.nm = s.org;
COPY (SELECT * EXCLUDE (org, hst) FROM c) TO 'runs.parquet' (FORMAT parquet, COMPRESSION zstd);
SELECT keyword_grp, grp, count(*) n FROM c WHERE keyword_grp <> grp GROUP BY ALL ORDER BY n DESC;
WITH k AS (SELECT grp, study, platform, count(*) n FROM c WHERE labeled_amplicon GROUP BY ALL),
     cap AS (SELECT grp, sum(least(n, 5)) amplicon_cap5 FROM k GROUP BY 1)
SELECT grp, sum((NOT labeled_amplicon)::int) not_amplicon, sum((NOT labeled_amplicon AND NOT in_catalog)::int) not_amplicon_new,
  sum(labeled_amplicon::int) amplicon, any_value(amplicon_cap5) amplicon_cap5 FROM c JOIN cap USING (grp) GROUP BY 1 ORDER BY 1;
SELECT host, organism, count(*) n FROM c WHERE keyword_grp <> grp AND grp = 'other vertebrate' GROUP BY ALL ORDER BY n DESC LIMIT 15;
SELECT host, organism, count(*) n FROM c WHERE keyword_grp = 'other vertebrate' AND grp <> keyword_grp GROUP BY ALL ORDER BY n DESC LIMIT 12;
SELECT host, organism, count(*) n FROM c WHERE keyword_grp = 'human' AND grp <> keyword_grp GROUP BY ALL ORDER BY n DESC LIMIT 6;
