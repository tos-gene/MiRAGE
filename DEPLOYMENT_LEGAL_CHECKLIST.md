# MiRAGE public-service release gate

This checklist is intentionally separate from the MIT software licence. Code publication and operation of a data-processing website create different obligations.

| Gate | Current prototype status | Required before a public service |
| --- | --- | --- |
| TargetScan scope | Research citation is shown; raw scores are not exported | Confirm the planned audience and use fit TargetScan's research-use statement; obtain written permission if public/commercial scope is broader. |
| HPA/TCGA attribution | Per-job attribution is generated | Show HPA/TCGA attribution in the UI and publications, preserve source/version records, and exclude controlled-access data without authorization. |
| Input rights | Required UI/API acknowledgement | Publish binding terms stating that users must own or be authorized to process the upload. |
| Privacy | Raw uploads are deleted after parsing; derived state/results remain | Publish a privacy notice stating what is collected, purpose, storage location, retention period, deletion/contact process, international transfers, and processors. |
| Security | Random job IDs; no user authentication | Use HTTPS. Add authentication and authorization before accepting confidential or sensitive research data; do not treat an unguessable result URL as access control. |
| Retention | No automatic expiry in the current prototype | Set and enforce a short retention period, automatic deletion, backups policy, and operator deletion procedure. |
| Human data | UI prohibits identifiable/controlled data | Keep the prohibition unless IRB/ethics review, participant consent, DUAs, security controls, and jurisdiction-specific privacy requirements have been approved. |
| IP ownership | MIT licence selected for MiRAGE code | Confirm author/employer/joint-inventor ownership and patent strategy with the institution before the public Git commit. |
| Operator disclosures | Placeholder deployment configuration | Replace placeholders with the responsible institution/operator, contact, governing terms, and jurisdiction-appropriate notices. |

Until every applicable gate is approved, deployment should remain a local or access-restricted research prototype using non-sensitive data.

